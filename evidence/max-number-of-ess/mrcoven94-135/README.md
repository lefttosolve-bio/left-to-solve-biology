# Certified finite bounds on the maximum number of ESS for $n = 132$ strategies

## Result

For $n = 132$ pure strategies, let $M(132)$ be the maximum number of evolutionarily stable strategies (ESS) attainable by a symmetric $132 \times 132$ payoff matrix. The exact integer verifier [`run.py`](run.py) proves:

$$140{,}378{,}773{,}425{,}872{,}589{,}619{,}200 \;\le\; M(132) \;\le\; 17{,}751{,}272{,}989{,}754{,}172{,}220{,}084{,}192{,}338{,}464{,}251{,}295.$$

Key quantitative benchmarks verified by exact cross-multiplication inside `run.py`:

* **First finite certified ESS count above $100$ sextillion ($10^{23}$):** $L = 140{,}378{,}773{,}425{,}872{,}589{,}619{,}200 > 1.40 \times 10^{23}$, and $L^{24} > 15{,}120^{132}$ (strictly exceeding the $4 \times 7$ benchmark growth rate $15{,}120^{1/24} \approx 1.493125$, with $L^{1/132} \approx 1.496617$).
* **Upper bound $95.296301\%$ below the Sperner benchmark $\binom{132}{66}$:** with $S = \binom{132}{66} = 377{,}389{,}666{,}165{,}540{,}953{,}244{,}592{,}352{,}291{,}892{,}721{,}700$ and $H = 17{,}751{,}272{,}989{,}754{,}172{,}220{,}084{,}192{,}338{,}464{,}251{,}295$, `run.py` asserts
  $$47{,}036{,}987{,}446\, S < 10^{12} H < 47{,}036{,}987{,}447\, S, \qquad 10{,}000\, H < 472\, S,$$
  so $H / \binom{132}{66} \in (0.047036987446,\, 0.047036987447)$.

## Lower bound construction ($50 + 54 + 28 = 132$)

`lower()` constructs a symmetric, nonpositive $132 \times 132$ integer payoff matrix $A = \mathrm{diag}(A_{50}, A_{54}, A_{28})$ with strictly negative diagonal entries:

1. **50-strategy block $A_{50}$ (5-row tree-structured grid, width 16):** row quotas `Q50 = (2, 2, 2, 3, 3)` over 16 column masks `C50`, integer scale `T = 10**12`, `M = 10**51`, row shifts `DELTA50`, and per-mask linear/quadratic perturbations `DATA50`. Exact Bareiss elimination over all 125 labeled spanning trees on 5 rows verifies 8,199 tree-column patterns, 7,653 accepted patterns, 611,503,392 candidate supports, and **579,731,688** distinct strict regular ESS supports (with 9 representatives checked directly).
2. **54-strategy block $A_{54}$ (5-row tree-structured grid, width 18):** row quotas `Q54 = (2, 3, 3, 3, 3)` over 18 column masks `C54` with shifts `DELTA54` and parameters `DATA54`. Exact verification yields 3,672 patterns, 3,426 accepted patterns, 3,133,606,384 candidate supports, and **3,002,782,560** distinct strict regular ESS supports (with 7 representatives checked directly).
3. **28-strategy block $A_{28}$ ($4 \times 7$ full rectangular grid):** the classic negative-diagonal rectangular block with **80,640** distinct strict regular ESS supports (16 orbit representatives checked directly).

Because each block is negative-definite on every certified ESS support with strictly negative equilibrium payoff ($-u, -v, -w < 0$) and strictly smaller payoffs on all inactive strategies, combining any triple $(x, y, z)$ with weights $(vw, uw, uv)$ produces a strict regular ESS of $A$ of support size 52 (cross-checked directly over all $9 \times 7 = 63$ representative pairs paired across the 16 right-block representatives). The product is:

$$L = 579{,}731{,}688 \times 3{,}002{,}782{,}560 \times 80{,}640 = 140{,}378{,}773{,}425{,}872{,}589{,}619{,}200.$$

## Upper bound proof

`upper()` proves $M(132) \le H$ for every symmetric $132 \times 132$ payoff matrix using exact integer recursion over permutation-weighted LYM/antichain bounds (all arithmetic in Python `int`, zero floats, zero rounding up of lower terms):

* **Structural invariants:** In any symmetric game, ESS supports form a Sperner antichain with no two supports sharing the same strict equilibrium profile. A support of size $s$ in a subgame of $N - p$ vertices carries exact permutation weight `weight(p, s) = factorial(N) // factorial(p + s) * factorial(s)`.
* **Sign-restricted triple and pair reductions:** Every vertex pair $\{i, j\}$ appearing inside ESS supports obeys weak inward payoff inequalities, giving rise to forbidden-edge constraints, ordered exchange recursions (`ordered`), two-leaf path charges (`path_charge`), and cycle/forest degree bounds (`by_degree`, `ranked`, `charge_at`, `limited`, `score_grid`).
* **Retained layers and transfer schedule:** Retained depths run from $p = 68$ down to $p = 62$, with exact integer transfer rates `TRANSFER = {61: 8, 62: 26, 63: 32, 64: 32, 65: 19, 66: 14}` (dividing `weight(p + 2, s)` cleanly by 32), piecewise boost multipliers `boost(e)` $\in \{64, 57, 44, 32\}$ and `up(e)` $\in \{64, 52, 42, 32, 25\}$, plus sharp occurrence-price LP dual certificates (`sharp`, `prices_to_try`) for $61 \le p \le 68$, $e \ge 3$.
* **Root cases ($b \in \{0, 1, 2\}$ singleton ESS):** Removing $b$ singleton ESS strategies eliminates those $b$ vertices from every non-singleton ESS support by Sperner incomparability. Evaluating `general(0)` for $b = 0$ and `j + max(ordered(0, 132 - j, j)) // factorial(132)` for $j \in \{1, 2\}$ yields:

| Singletons $b$ | Exact integer upper bound |
| --- | ---: |
| 0 | `17,751,272,989,754,172,220,084,192,338,464,251,295` |
| 1 | `7,536,068,867,169,899,261,341,809,565,115,602,167` |
| 2 | `4,284,510,969,103,086,556,260,108,142,798,634,878` |

Before flooring by $132!$, `run.py` asserts the exact rational identity:

$$7{,}850{,}206{,}312{,}690{,}613{,}394{,}432 \cdot \mathrm{total} = 139{,}351{,}155{,}282{,}462{,}580{,}985{,}383{,}185{,}900{,}980{,}767{,}339{,}986{,}059{,}174{,}001{,}572{,}258{,}387 \cdot 132!.$$

Taking $\max(1, \text{cases})$ certifies $M(132) \le 17{,}751{,}272{,}989{,}754{,}172{,}220{,}084{,}192{,}338{,}464{,}251{,}295$.

## Verification & Reproducibility

* **Self-contained pure Python 3.12 stdlib:** imports only `bisect`, `functools`, `itertools`, `json`, `math`. Zero floating-point arithmetic, zero division-by-float, zero external libraries.
* **Assertion guard:** `if not __debug__: raise SystemExit(1)` guarantees that `python3 -O run.py` and `python3 -OO run.py` exit immediately with status code `1`.
* **Offline 1-CPU Docker replay** (`lts-biology-run:ba0c7bb96b07`, `--network=none --cpus=1 --memory=4g`):
  * Output: `{"interval": ["140378773425872589619200", "17751272989754172220084192338464251295"]}`
  * Timing & memory: `4.49 s` wall, `4.45 s` CPU, `105.0 MiB` peak RSS.

## Credits

This finite certificate builds directly on the $n = 131$ (#1109), $n = 130$ (#1108), $n = 129$ (#1105), $n = 128$ (#1106), and $n = 127$ (#1104) finite ESS upper-bound frameworks, the tree-grid lower-bound methodology of #1059 / #993 / #985, and the $4 \times 7$ rectangular construction of #53, extending the uninterrupted verified finite ESS sequence through $n = 132$ (#1109, #1108, #1106, #1105, #1104, #1103, #1102, #1101, #1100, #1099, #1098, #1097, #1096, #1095, #1092, #1091, #1090, #1089, #1086, #1080, #1072, #1066–#952, #53).

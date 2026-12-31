# Certified finite bounds on the maximum number of ESS for $n = 133$ strategies

## Result

For $n = 133$ pure strategies, let $M(133)$ be the maximum number of evolutionarily stable strategies (ESS) attainable by a symmetric $133 \times 133$ payoff matrix. The exact integer verifier [`run.py`](run.py) proves:

$$213{,}251{,}495{,}739{,}768{,}867{,}225{,}600 \;\le\; M(133) \;\le\; 35{,}154{,}537{,}742{,}015{,}129{,}530{,}228{,}025{,}230{,}151{,}697{,}201.$$

Key quantitative benchmarks verified by exact cross-multiplication inside `run.py`:

* **Over $213$ sextillion certified ESSs:** $L = 213{,}251{,}495{,}739{,}768{,}867{,}225{,}600 > 2.13 \times 10^{23}$, and $L^{24} > 15{,}120^{133}$ (with $L^{1/133} \approx 1.496972$, well above the $4 \times 7$ benchmark $15{,}120^{1/24} \approx 1.493125$).
* **First finite certified upper bound more than $95.3\%$ below Sperner $\binom{133}{66}$:** with $S = \binom{133}{66} = 749{,}146{,}650{,}746{,}521{,}593{,}754{,}190{,}788{,}877{,}936{,}298{,}300$ and $H = 35{,}154{,}537{,}742{,}015{,}129{,}530{,}228{,}025{,}230{,}151{,}697{,}201$, `run.py` asserts
  $$46{,}926{,}109{,}469\, S < 10^{12} H < 46{,}926{,}109{,}470\, S, \qquad 1{,}000\, H < 47\, S,$$
  so $H / \binom{133}{66} \in (0.046926109469,\, 0.046926109470)$, i.e., **$95.307389\%$ below $\binom{133}{66}$**.

## Lower bound construction ($51 + 54 + 28 = 133$)

`lower()` constructs a symmetric, nonpositive $133 \times 133$ integer payoff matrix $A = \mathrm{diag}(A_{51}, A_{54}, A_{28})$ with strictly negative diagonal entries:

1. **51-strategy block $A_{51}$ (5-row tree-structured grid, width 17):** row quotas `Q51 = (3, 3, 3, 2, 2)` over 17 column masks `C51`, integer scale `T = 10**14`, `M = 10**56`, row shifts `DELTA51`, and per-mask perturbations `DATA51`. Exact Bareiss elimination over all 125 labeled spanning trees on 5 rows verifies 8,910 patterns, 8,373 accepted patterns, 927,645,576 candidate supports, and **880,679,084** distinct strict regular ESS supports (with 9 representatives checked against the full matrix).
2. **54-strategy block $A_{54}$ (5-row tree-structured grid, width 18):** row quotas `Q54 = (2, 3, 3, 3, 3)` over 18 column masks `C54` with shifts `DELTA54` and parameters `DATA54`. Exact verification yields 3,672 patterns, 3,426 accepted patterns, 3,133,606,384 candidate supports, and **3,002,782,560** distinct strict regular ESS supports (with 7 representatives checked against the full matrix).
3. **28-strategy block $A_{28}$ ($4 \times 7$ complete rectangular grid):** yields **80,640** distinct strict regular ESS supports (16 orbit representatives checked against the full matrix).

Checking every padded representative against the full $133 \times 133$ block-diagonal matrix confirms vanishing cross-block terms, exact active payoff equality $-u, -v, -w < 0$, strictly smaller inactive payoffs in every block, and combined support size 53 over all $9 \times 7 \times 16 = 1{,}008$ representative triples. The exact product is:

$$L = 880{,}679{,}084 \times 3{,}002{,}782{,}560 \times 80{,}640 = 213{,}251{,}495{,}739{,}768{,}867{,}225{,}600.$$

## Upper bound proof

`upper()` proves $M(133) \le H$ for every symmetric $133 \times 133$ payoff matrix using exact integer recursion over permutation-weighted LYM/antichain bounds (pure Python `int`, zero floats):

* **Permutation weights & structural constraints:** Each ESS support of size $s$ in a subgame of $N - p$ vertices carries exact weight `weight(p, s) = factorial(133) // factorial(p + s) * factorial(s)`. Weak inward payoff inequalities enforce forbidden-edge, triple-incidence, ordered-exchange (`ordered`), two-leaf path-charge (`path_charge`), and forest/cycle degree bounds (`by_degree`, `ranked`, `charge_at`, `limited`, `score_grid`).
* **Retained layers & transfer schedule:** Retained layers are evaluated bottom-up from $p = 69$ down to $p = 62$, with exact transfer rates `TRANSFER = {61: 8, 62: 25, 63: 32, 64: 32, 65: 32, 66: 16, 67: 12}` (every `weight(p + 2, s)` divisible by 32), piecewise boost rules `boost(e)` $\in \{64, 55, 47, 39, 32\}$ and `up(e)` $\in \{62, 55, 41, 37, 32, 25\}$, and exact sharp occurrence-price LP dual certificates (`sharp`) across $61 \le p \le 69$, $e \ge 3$.
* **Root cases ($b \in \{0, 1, 2\}$ singleton ESS):** Separating $b$ singleton ESS vertices via Sperner incomparability and evaluating `general(0)` ($b = 0$) alongside `j + max(ordered(0, 133 - j, j)) // factorial(133)` ($j \in \{1, 2\}$) gives:

| Singletons $b$ | Exact integer upper bound |
| --- | ---: |
| 0 | `35,154,537,742,015,129,530,228,025,230,151,697,201` |
| 1 | `7,235,474,408,467,261,388,409,192,574,231,675,356` |
| 2 | `4,238,594,595,122,051,888,766,989,667,084,098,688` |

Before flooring by $133!$, `run.py` asserts the exact rational identity:

$$10^9 \cdot \mathrm{total} = 35{,}154{,}537{,}742{,}015{,}129{,}530{,}228{,}025{,}230{,}151{,}697{,}201{,}712{,}374{,}901 \cdot 133!.$$

Taking $\max(1, \text{cases})$ certifies $M(133) \le 35{,}154{,}537{,}742{,}015{,}129{,}530{,}228{,}025{,}230{,}151{,}697{,}201$.

## Verification & Reproducibility

* **Self-contained pure Python 3.12 stdlib:** imports only `bisect`, `functools`, `itertools`, `json`, `math`. Zero floating-point arithmetic and zero external dependencies.
* **Assertion guard:** `if not __debug__: raise SystemExit(1)` ensures `python3 -O run.py` and `python3 -OO run.py` exit immediately with code `1`.
* **Offline 1-CPU Docker replay** (`lts-biology-run:ba0c7bb96b07`, `--network=none --cpus=1 --memory=4g`):
  * Output: `{"interval": ["213251495739768867225600", "35154537742015129530228025230151697201"]}`
  * Timing & memory: `4.75 s` wall, `4.73 s` CPU, `54.0 MiB` peak RSS.

## Credits

This finite certificate builds on the $n = 132$ companion stage and the $n = 131$ (#1109), $n = 130$ (#1108), $n = 129$ (#1105), $n = 128$ (#1106), and $n = 127$ (#1104) finite ESS upper-bound frameworks, the 5-row tree-grid lower-bound methodology of #1059 / #993 / #985, and the $4 \times 7$ rectangular block of #53, continuing the uninterrupted finite ESS verification chain (#1109–#952, #53).

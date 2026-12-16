# Certified finite bounds on the maximum number of ESS for $n = 134$ strategies

## Result

For $n = 134$ pure strategies, let $M(134)$ be the maximum number of evolutionarily stable strategies (ESS) attainable by a symmetric $134 \times 134$ payoff matrix. The exact integer verifier [`run.py`](run.py) proves:

$$317{,}530{,}874{,}742{,}690{,}931{,}015{,}680 \;\le\; M(134) \;\le\; 69{,}460{,}877{,}457{,}217{,}482{,}172{,}888{,}569{,}944{,}762{,}253{,}578.$$

Key quantitative benchmarks verified by exact cross-multiplication inside `run.py`:

* **Over $317.5$ sextillion certified ESSs:** $L = 317{,}530{,}874{,}742{,}690{,}931{,}015{,}680 > 3.17 \times 10^{23}$, and $L^{24} > 15{,}120^{134}$ (with $L^{1/134} \approx 1.496809$, exceeding the $4 \times 7$ benchmark $15{,}120^{1/24} \approx 1.493125$).
* **Upper bound $95.364000\%$ below the Sperner benchmark $\binom{134}{67}$:** with $S = \binom{134}{67} = 1{,}498{,}293{,}301{,}493{,}043{,}187{,}508{,}381{,}577{,}755{,}872{,}596{,}600$ and $H = 69{,}460{,}877{,}457{,}217{,}482{,}172{,}888{,}569{,}944{,}762{,}253{,}578$, `run.py` asserts
  $$46{,}359{,}999{,}999\, S < 10^{12} H < 46{,}360{,}000{,}000\, S, \qquad 2{,}000\, H < 93\, S,$$
  so $H / \binom{134}{67} \in (0.046359999999,\, 0.046360000000)$, i.e., **$95.364000\%$ below $\binom{134}{67}$**.

## Lower bound construction ($49 + 57 + 28 = 134$)

`lower()` constructs a symmetric, nonpositive $134 \times 134$ integer payoff matrix $A = \mathrm{diag}(A_{49}, A_{57}, A_{28})$ with strictly negative diagonal entries:

1. **49-strategy block $A_{49}$ (5-row tree-structured grid, width 16):** row quotas `Q49` over 16 column masks `C49`, integer scale `10**14`, `M = 10**57`, shifts `DELTA49`, and perturbations `DATA49`. Exact Bareiss elimination over all 125 labeled spanning trees verifies 15,003 patterns, 13,890 accepted patterns, 408,463,630 candidate supports, and **387,265,024** distinct strict regular ESS supports (9 representatives checked against the full matrix).
2. **57-strategy block $A_{57}$ (5-row tree-structured grid, width 19):** defined by `GAME57` at integer scale `10**15`. Exact verification over all 125 spanning trees yields 15,610 patterns, 14,251 accepted patterns, 10,631,621,696 candidate supports, and **10,167,803,988** distinct strict regular ESS supports (3 representatives checked against the full matrix).
3. **28-strategy block $A_{28}$ ($4 \times 7$ complete rectangular grid):** yields **80,640** distinct strict regular ESS supports (16 orbit representatives checked against the full matrix).

Checking every padded representative against the full $134 \times 134$ block-diagonal matrix verifies zero cross-block terms, exact active payoff equality $-u, -v, -w < 0$, strictly smaller inactive payoffs in every block, and combined support size 53 over all $9 \times 3 \times 16 = 432$ representative triples. The exact product is:

$$L = 387{,}265{,}024 \times 10{,}167{,}803{,}988 \times 80{,}640 = 317{,}530{,}874{,}742{,}690{,}931{,}015{,}680.$$

## Upper bound proof

`upper()` proves $M(134) \le H$ for every symmetric $134 \times 134$ payoff matrix using exact integer recursion over permutation-weighted LYM/antichain bounds (pure Python `int`, zero floats):

* **Permutation weights & structural constraints:** Each ESS support of size $s$ in a subgame of $N - p$ vertices carries exact weight `weight(p, s) = factorial(134) // factorial(p + s) * factorial(s)`. Weak inward payoff inequalities yield forbidden-edge, triple-incidence, ordered-exchange (`ordered`), two-leaf path-charge (`path_charge`), and forest/cycle degree bounds (`by_degree`, `ranked`, `charge_at`, `limited`, `score_grid`).
* **Retained layers & transfer schedule:** Retained layers are evaluated bottom-up from $p = 69$ down to $p = 63$, with exact transfer rates `TRANSFER = {62: 8, 63: 26, 64: 32, 65: 32, 66: 16, 67: 12}` (every `weight(p + 2, s)` divisible by 32), piecewise boost rules `boost(e)` $\in \{64, 52, 43, 32\}$ and `up(e)` $\in \{62, 55, 41, 37, 32, 25\}$, and exact sharp occurrence-price LP dual certificates (`sharp`) across $62 \le p \le 69$, $e \ge 3$.
* **Root cases ($b \in \{0, 1, 2\}$ singleton ESS):** Separating $b$ singleton ESS vertices via Sperner incomparability and evaluating `general(0)` ($b = 0$) alongside `j + max(ordered(0, 134 - j, j)) // factorial(134)` ($j \in \{1, 2\}$) gives:

| Singletons $b$ | Exact integer upper bound |
| --- | ---: |
| 0 | `69,460,877,457,217,482,172,888,569,944,762,253,578` |
| 1 | `30,041,895,453,010,026,810,257,832,263,995,892,678` |
| 2 | `17,092,494,209,990,840,695,737,636,524,296,617,511` |

Before flooring by $134!$, `run.py` asserts the exact rational identity:

$$125 \cdot \mathrm{total} = 8{,}682{,}609{,}682{,}152{,}185{,}271{,}611{,}071{,}243{,}095{,}281{,}697{,}297 \cdot 134!.$$

Taking $\max(1, \text{cases})$ certifies $M(134) \le 69{,}460{,}877{,}457{,}217{,}482{,}172{,}888{,}569{,}944{,}762{,}253{,}578$.

## Verification & Reproducibility

* **Self-contained pure Python 3.12 stdlib:** imports only `bisect`, `functools`, `itertools`, `json`, `math`. Zero floating-point arithmetic and zero external dependencies.
* **Assertion guard:** `if not __debug__: raise SystemExit(1)` ensures `python3 -O run.py` and `python3 -OO run.py` exit immediately with code `1`.
* **Offline 1-CPU Docker replay** (`lts-biology-run:ba0c7bb96b07`, `--network=none --cpus=1 --memory=4g`):
  * Output: `{"interval": ["317530874742690931015680", "69460877457217482172888569944762253578"]}`
  * Timing & memory: `4.95 s` wall, `4.96 s` CPU, `113.3 MiB` peak RSS.

## Credits

This finite certificate builds on the $n = 132$ and $n = 133$ companion stages and the $n = 131$ (#1109), $n = 130$ (#1108), $n = 129$ (#1105), $n = 128$ (#1106), and $n = 127$ (#1104) finite ESS upper-bound frameworks, the 5-row tree-grid lower-bound methodology of #1059 / #993 / #985, and the $4 \times 7$ rectangular block of #53, extending the uninterrupted finite ESS verification chain through $n = 134$ (#1109–#952, #53).

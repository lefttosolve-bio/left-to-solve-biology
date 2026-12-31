# 2D Mixed Rational/Integer Auxiliary Balance, Exact $S_3 \times S_3$ Tilted Covariance, Cauchy–Schwarz $S(2,4,109)$ Bonus, and Full-Slope $3$-$E$ / $a=3$ Options for the Maximum ESS Problem

For the [maximum ESS problem](https://lefttosolve.com/biology/p/max-number-of-ess) put

$$
\ell = 1.497514220700,\qquad B = 981,\qquad K = 64,\qquad n = 28KB = 1757952,
\qquad m_* = 1 + \lfloor \ell^{1792} \rfloor,\qquad N_* = m_*^B.
$$

The explicit symmetric integer partnership matrix below has at least $N_*$ distinct strict local maxima on the simplex. Thus

$$
1.497514220700 < N_*^{1/n} \le \gamma \le 2.
$$

This improves the certified lower bound by **$+0.000000206900$ ($+206.9\text{ ppb}$)** over `#693 (mrcoven94-9)` (`1.497514013800`) and by **$+0.000000716200$ ($+716.2\text{ ppb}$)** over [#637 (`mrcoven94-8`)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/637) (`1.497513504500`).

## Credits and Lineage

This submission (`mrcoven94-10`) builds directly upon `mrcoven94-9` (`1.497514013800`) and the full lineage of prior records: [#637 (mrcoven94-8)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/637), [#627 (mrcoven94-7)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/627), [#613 (mrcoven94-6)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/613), [#605 (mrcoven94-5)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/605), [#592 (mrcoven94-4)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/592), [#572 (mrcoven94-3)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/572), [#483 (mrcoven94-2)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/483), [#462 (mrcoven94-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/462), and [#454](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/454), alongside [#684 (darbybailey)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/684), [#445 (Nyovelt-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/445), [#420 (TheBeems-3)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/420), #380 and #350 by TheBeems, [#272](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/272), [#53 (jaykobdetar-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/53), and woud420. The twelve-cell double-adjustment face construction draws on `@brownjasonlee` (desk #7250 and #7258). Foundational credit goes to Haigh (1988, 1989), Vickers–Cannings (1988), Bomze (1992), and Broom–Cannings–Vickers (1993) for formulating and developing the maximum ESS problem and partnership-game framework.

## Summary of New Structural Upgrades over `mrcoven94-9`

Retaining the exact $S(2, 4, 109)$ Steiner design ($B=981$, $K=64$, $n=1757952$), local $4\times 7$ reward $Q$ ($w_j = 21$ for $j < 3$, $w_j = 22$ for $j \ge 3$), and cycle-weighted functional-digraph machinery of `mrcoven94-9`, we introduce **five coupled structural upgrades**, all verified in pure Python 3.12 stdlib exact integer and `Fraction` arithmetic (zero floating-point literals or operations anywhere in `run.py`):

1. **2D Mixed Rational/Integer Auxiliary Balance $(Y_A @ \tfrac{42}{43},\; Y_6 @ 1)$ on `PARTS = 2` ($n_0 = 491, n_1 = 490$)**:
   - Exploiting the weight asymmetry $21 + 22 = 43$ between columns $\{0,1,2\}$ and $\{3,4,5,6\}$, 1-step and 2-step invisible moves ($s = 0$, $\text{raw}(d) = 0$) swapping a column in $\{0,1,2\}$ against a column in $\{3,4,5\}$ attain exact stationary step denominator $43$ with $Y_A \equiv \tfrac{42}{43} \pmod 2$ and $Y_6 \equiv 0 \pmod 2$.
   - We partition the $B = 981$ lines into `PARTS = 2` parts ($g \bmod 2$: $n_0 = 491$, $n_1 = 490$) and prescribe **two** auxiliary constraints per part (`RANK = 628,933`):
     - $43 \sum_{g \equiv p} Y_A = 43 \cdot 24 K n_p + 42$ where $Y_A = \sum_{j \in \{0,1,2\}}(x_{4j} + x_{4j+2})$ (`SWAP_A = (0, 2, 4, 6, 8, 10)`),
     - $\sum_{g \equiv p} Y_6 = 8 K n_p + 1$ where $Y_6 = x_{24} + x_{26}$ (`SWAP_B = (24, 26)`).
   - This unlocks two large, completely disjoint auxiliary pools per part:
     - **`AUX_43`** ($8,640$ distinct 11-cell grids per $m$, $34,560$ total) + **`PJ_43`** ($1,296$ distinct 12-cell grids each at $m = \pm 12$, $2,592$ total),
     - **`AUX_ODD`** ($5,760$ distinct 11-cell grids per $m$, $23,040$ total) + **`PJ_ODD`** ($864$ distinct 12-cell grids each at $m = \pm 12$, $1,728$ total),
     preserving an exact $3:2$ weight ratio (`2 * plain_43 == 3 * plain_odd`) on every line class.
   - `uniform_certificate()` is strengthened for the $43$-denominator coordinates/gaps and $\|M_e\|_2 \le 44$: `HBOUND = 1000000 * RANK**2 * 24**K_MAX`, `T = 1 + HBOUND**2 * QBOUND + 43 * (44 * HBOUND + 1) * HBOUND**2 * QBOUND**2 * L`, verifying `43 * shift < 1`, `43 * (44 * HBOUND + 1) * QBOUND * shift < 1`, and $\min(x_{\mathrm{pos}}) \ge 1/43$, $\min(\text{gap}) \ge 1/43$ on every `AUX_43` and `PJ_43` face in `cat()`.
2. **Exact $S_3 \times S_3$ Tilted Covariance Certification and 2D Fourier Inversion (`extra_balance()`)**:
   - Using the whitened 2D quadratic energy $E_v = (2 u_A^2 + 2 u_A u_6 + 4 u_6^2) + (2 w_A^2 + 2 w_A w_6 + 4 w_6^2)$ (which satisfies $\mathbb{E}_V[E_v] = 344$, $E_v \le 688$ on every `sw`/`flip` orbit, and achieves zero AM–GM gap against $\sqrt{\det M} = \sqrt{29584/7}$), we certify the exact $7 \times 7$ tilted covariance via a pure-rational $S_3(\{0,1,2\}) \times S_3(\{3,4,5\}) \times \{6\}$ block PSD test (`check_s3_s3_bounds()`).
   - At `DIV = 5000`, this certifies $M_{\mathrm{lo}} \succeq 0.9873 \cdot \tfrac{43}{3} H$, $M_{\mathrm{hi}} \preceq 1.0023 \cdot \tfrac{43}{3} H$, $r_{\mathrm{far}} = 0.955$, $\alpha = 0.9945$ ($r_{\mathrm{eff}} > 0.9818$), $b = 178$, and total energy cap `cap = 350.88 * K * B` (`lhs < lm / 10^6`).
   - Exact 2D Fourier inversion on $[-\pi/2, \pi/2]^2$ combines $E$-parity corner killers ($N_{1111} \ge 20$, $N_{1100} \ge 100$ on $\ge 380$ plain lines per part, $< \text{lm}/10^9$), 2D high-variance lower tails for $N_{(0,4)} \ge 500$ and $N_{(0,2)} \ge 400$ per part ($< \text{lm}/10^9$), and six binary-exponentiated `tilted_1d()` checks ($q_1 \ge 900{,}000$, $q_2 \ge 2{,}600{,}000$, $|q_{12}| \le 500{,}000$, $N_{40} \ge 1500$, $N_{20} \ge 1200$, each $< G^B / 10^{300}$). By the Schur complement on $(e_1, e_2) = \tfrac{1}{\sqrt{29}}((2,5),(5,-2))$, $\lambda_{\min}(V) \ge 760{,}000$, yielding retention $> 0.99937$ per part and AM–GM lower bound $\mathrm{signs} \ge 0.99937^2 \cdot 448 / (\text{UP}^2 \cdot \mathrm{cap}^2)$.
3. **Exact $S(2, 4, 109)$ Cauchy–Schwarz Giant-Tree Bonus (`forest_bonus()`)**:
   - Instead of only bounding the unconditional expectation of giant-tree 2-edge lines, `forest_bonus()` verifies the exact pairwise line-intersection counts of `LINES` (`eq = 981`, `inter1 = 137,340`, `disj = 824,040`) and computes the exact mean $\mu_i$ and variance $\mathrm{Var}_i$ of $G = c_0 n_0 + c_1 n_1$ for every giant size $i = N - j$, folding the exact giant-tree 3-edge double-counting correction $-\tfrac{64}{i^3}(\tfrac{9}{4}\text{inc\_log} + \tfrac{3}{4}\text{dis\_log})$ directly into $c_0$.
   - Since wide marks require at least one non-giant vertex, they never touch $n_0$ lines and touch at most $k$ of the $n_1$ lines; conditioning on survival via Cauchy–Schwarz yields $\mathbb{E}[G \mid \text{survive}] - k c_1 \ge \mu_i - \sqrt{\tfrac{1 - \text{survive}}{\text{survive}}\,\mathrm{Var}_i} - k c_1$ in exact integer arithmetic.
4. **Full Disjoint 43-Slope $3$-$E$ on 2-Edge Lines (`gen3e_check()`, `options()`, `weight()`)**:
   - Removing `mrcoven94-9`'s $|\operatorname{supp}(s)| \le 2$ restriction on `GEN3E`, we admit **all** non-collinear triples of oriented $E$-slopes orthogonal to $n_4$ except those matching the `{0, 2, >=3}` support-size pattern of `3E_ew`, preserving exact disjointness from `3E_ew` on 1-edge+wide lines while exhaustively verifying $\max |2\times 2\text{ minor}| \le 10$ across all 43 oriented $E$-slopes.
   - This raises incident 2-edge line weight to $\ge 1.032105\,w^2$ (`inc_log = 0.031600`) and disjoint 2-edge line weight to $\ge 1.048490\,w^2$ (`dis_log = 0.047350`).
5. **Canonical Zero-Sharing `TRI + F` and `3E_ew + F` on $a = 3$ Lines (Eliminating `m2_b` and `triple` from `loss`)**:
   - On 3-edge lines $(e_0, e_1, e_2)$, we add canonical `sh = 1` (zero sharing!) `TRI(e_0, e_1) + F(e_2)` and `TRI(e_0, e_2) + F(e_1)` options, raising 3-edge line weight to $\ge 1.028\,w^3$ (`non_sep <= 7.4%`, `p_3e = 0.361`).
   - On 2-edge+wide lines $(e_1, e_2, w)$ (including split-4-wide), we add canonical `sh = 1` `TRI(e_1, e_2) + F(w)`, `3E_ew(e_1, w) + F(e_2)`, and `3E_ew(e_2, w) + F(e_1)` options, raising 2-edge+wide line weight to $\ge 1.017\,w^2 w_{\mathrm{wide}}$ (`non_sep <= 31.5%`, `p_wide = 0.527`).
   - Both strictly exceed their center + auxiliary excess (`1/exp_lo(step_3e + 2*943/(1000*450)) <= 1.028` and `1/exp_lo(step_3w + 2*943/(1000*450)) <= 1.017`), completely eliminating both `m2_b` and `triple` from the forest loss! `exact_lam_L` widens the verified `E+H` ratio envelope to $\alpha_3 \in [0.155, 0.185]$ and $\alpha_4 \in [0.130, 0.160]$ across all $a \in \{0, 1, 2\}$ and auxiliary lines.

## Matrix Construction

Use the $N = 109$ residues modulo $109$ as points. For every nonzero sixth power $u \in \mathbb{F}_{109}^\times$ with representative $u < 109/2$ and every residue $t \in \mathbb{Z}/109\mathbb{Z}$, sort the four entries of $t + u(0, 1, 3, 60) \pmod{109}$. Deduplicating and sorting lexicographically produces $B = 981$ lines in which every unordered pair of points appears exactly once ($5886$ pairs) and every point lies on exactly $36$ lines. Group $g \in \{0, \ldots, 980\}$ corresponds to line $g$ and has $K = 64$ slots $p = 0, \ldots, 63$, each holding a $4 \times 7$ grid in column-major order ($n = 28KB = 1757952$ coordinates total).

For grid masses $x$, let $b_j(x) = x_{4j} + x_{4j+1}$ sum rows $0$ and $1$ in column $j$, and let $Z(x) = b_0 + b_1 + b_2$. Assign the seven columns to line positions via colors $(0, 1, 2, 0, 1, 2, 3)$ shifted by $p \bmod 4$, with sign $+1$ for $p < 32$ and $-1$ for $p \ge 32$. The linear system $Mx = b$ has $r = 10KB + B + (N-1) + 2\cdot\text{PARTS} = 628933$ rows:

1. For each grid, $7$ column sums of $16$ and the first $3$ row sums of $28$ (implying the fourth row sum is $28$).
2. For each group $g$, total $Z = 24K - 2 = 1534$.
3. For each point $v \in \{1, \ldots, 108\}$, zero total signed color mass $b_j$ across all groups.
4. Partition groups into `PARTS = 2` parts by $g \bmod 2$ ($n_0 = 491$ even lines, $n_1 = 490$ odd lines). With $Y_A(x) = \sum_{j \in \{0,1,2\}}(x_{4j} + x_{4j+2})$ and $Y_6(x) = x_{24} + x_{26}$, prescribe in each part $p \in \{0, 1\}$:
   $$
   43 \sum_{g \equiv p \pmod 2} Y_A = 43 \cdot 24 K n_p + 42,
   \qquad
   \sum_{g \equiv p \pmod 2} Y_6 = 8 K n_p + 1.
   $$

Let $L = 112KB = 7031808$. The block-diagonal symmetric reward $Q$ acts on column $j$ with entries $(a, b, c, d)$ by

$$
w_j\bigl((a-b)^2 + (c-d)^2\bigr) + 6(a+b-c-d)^2,
\qquad w_j = 21\ (j < 3),\quad w_j = 22\ (j \ge 3),
$$

with $\|Q\|_2 \le q = 64$ and $\|M_e\|_2 \le 44$ for every column of $M$. Put $h = 1000000\,r^2 \cdot 24^{22}$,

$$
T = 1 + h^2 q + 43(44h + 1) h^2 q^2 L,
\qquad A = L^2 Q - T(LM - b\mathbf{1}^T)^T(LM - b\mathbf{1}^T).
$$

In variables $x = Lp$ on the simplex $\Delta_{n-1}$, the quadratic payoff is $p^T A p = x^T Q x - T\|Mx - b\|^2$.

## Local Face Catalogue and Mask Disjointness

Starting from the $560$ ordinary $10$-cell tree grids ($80640$ labeled arrays $V$) and their $18$ fundamental cycle directions $D_e$, for each multiplier $m \in \{-12, -4, +4, +12\}$ `cat()` solves all 1-cell and 2-cell stationarity systems with strictly positive gaps on all remaining absent cells:

| Family | Cells | $z \bmod 2$ | $(Y_A, Y_6)$ signature | Count ($|m|=12$) | Count ($|m|=4$) | Role |
|---|---:|---:|---|---:|---:|---|
| $V$ | 10 | 0 | $(\text{even}, \text{even})$ | 80,640 total | (no $m$) | Ordinary grid |
| $E_m$ | 11 | 1 | $(\text{even}, \text{even})$ | 28,800 | 23,040 | Primary group ($Z$-slope $1$) |
| $F_{m,e}$ | 11 | 0 | $(\text{even}, \text{even})$ | 13,728 / 5,952 (edge); 576 / 192 (3w); 1,152 (4w) | 13,344 / 5,952; 576 / 192; 1,152 | Edge / wide direction ($Z$-slope $0$) |
| $H_m$ | 11 | 0 | $(\text{even}, \text{even})$ | 0 | 1,728 | Joint $E+H$ partner ($Z$-slope $2$) |
| `AUX_43` | 11 | 0 | $(\equiv \tfrac{42}{43} \bmod 2,\; \text{even})$ | 8,640 | 8,640 | Part $Y_A$-balance ($Z$-slope $0$, den $43$) |
| `AUX_ODD` | 11 | 0 | $(\text{even}, \text{odd})$ | 5,760 | 5,760 | Part $Y_6$-balance ($Z$-slope $0$, odd) |
| $P_{m,e}$ (`DOUBLE`) | 12 | 1 | $(\text{even}, \text{even})$ | 31,104 total | (all $(m,e)$) | Combined $E + F_e$ |
| $F_{2,m,n_4}$ (`F2`) | 12 | 0 | $(\text{even}, \text{even})$ | 13,680 | 13,440 | Combined 2-edge ($s_i = s_j = 0$, unimodular) |
| `PJ_43` | 12 | 1 | $(\equiv \tfrac{42}{43} \bmod 2,\; \text{even})$ | 1,296 | 0 | Combined $E + \text{AUX\_43}$ (2,592 total) |
| `PJ_ODD` | 12 | 1 | $(\text{even}, \text{odd})$ | 864 | 0 | Combined $E + \text{AUX\_ODD}$ (1,728 total) |

`cat()` explicitly checks exact mask uniqueness across multipliers for $E$, `DOUBLE`, `PJ_43`, and `PJ_ODD`, pairwise mask disjointness across all families ($F$, $H$, `AUX_43`, `AUX_ODD`, `P`, `F2`, `PJ_43`, `PJ_ODD`), $\min(x_{\mathrm{pos}}) \ge 1/43$ and $\min(\text{gap}) \ge 1/43$ on all denominator-$43$ faces, exact `F_SLOPE` uniqueness for wide $F$ masks, and $\max|2\times 2\text{ minor}| = 1$ across all $F_2$ faces.

## Execution, Witnesses, and Offline Docker Verification

Run `python3 -I run.py` under Python 3.12 (standard library only; zero floats). The script rejects `-O`/`-OO` (`if not __debug__: raise SystemExit(1)` with `0 B` output), verifies `uniform_certificate()`, builds and certifies all catalogues (`cat()`, `pair_check()`, `gen3e_check()`, `check_moments()`), verifies `center()`, `tails()`, `extra_balance()`, and `forest_bonus()`, constructs `first = next(supports(cats))` (exact `RANK = 628,933` active cells), verifies four explicit full-rank witnesses in `check_witnesses()` (`F2`, simultaneous `PJ_43`+`PJ_ODD` on Part 0, a `SPECIAL` 2-cycle with $\det([[1,-1],[1,1]]) = 2 \neq 0$, and a non-collinear full-slope `3-E` triple with two size $\ge 3$ $E$-slopes), and prints:

```json
{"interval": ["1.497514220700", "2"]}
```

Verified in the official offline container (`lts-biology-run:ba0c7bb96b07`, `--network none --cpus 1 --memory 2g --memory-swap 2g --pids-limit 128 --read-only --tmpfs /tmp:size=256m --cap-drop ALL --security-opt no-new-privileges`, mounting only `run.py:ro`):
- **AST audit**: stdlib-only imports (`collections`, `fractions`, `itertools`, `math`), `0` float/complex literals, `0` `float()` calls, `0` undefined names.
- **`-O` / `-OO`**: both exit `1` with `0 B` stdout/stderr.
- **`getrusage` inner profile**: `79.98 s` user, `1.63 s` sys (`81.61 s` total CPU), `132.93 s` inner wall under concurrent host load, **`213,260 KiB` (`208.26 MiB`) peak RSS** (well under `150 s` / `350 MiB`).
- **Two bare standalone runs**: both exit `0`, `0 B` stderr, `38 B` stdout byte-identical to each other and to `claim.json`.

# $\mathrm{TD}(4, 35)$ Asymptotic Certificate for the Maximum ESS Problem ($1.497514400044 \le \gamma \le 2$)

For the [maximum ESS problem](https://lefttosolve.com/biology/p/max-number-of-ess) put

$$
\ell = 1.497514400044,\qquad M = 35,\qquad N = 4M = 140,\qquad B = M^2 = 1225,\qquad R = 139,\qquad K = 64,
$$

$$
n = 28KB = 2{,}195{,}200,\qquad m_* = 1 + \lfloor \ell^{1792} \rfloor,\qquad N_* = m_*^B.
$$

The explicit symmetric integer partnership matrix defined in `run.py` has at least $N_*$ distinct strict local maxima (evolutionarily stable strategies) on the simplex $\Delta_{n-1}$. Thus

$$
1.497514400044 < N_*^{1/n} \le \gamma \le 2.
$$

This breaks the `1.497514400000` barrier, strictly improving the certified asymptotic lower bound by:
- **$+0.000000048318$ ($+48.318\text{ ppb}$)** over the prior $\mathrm{TD}(4, 35)$ certificate `mrcoven94-27` (`1.497514351726`),
- **$+0.000000179344$ ($+179.344\text{ ppb}$)** over `#736 (mrcoven94-10)` (`1.497514220700`),
- **$+0.000000386244$ ($+386.244\text{ ppb}$)** over `#693 (mrcoven94-9)` (`1.497514013800`), and
- **$+0.000000895544$ ($+895.544\text{ ppb}$)** over [#637 (`mrcoven94-8`)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/637) (`1.497513504500`).

## Credits and Lineage

This submission builds directly on the complete lineage of records on `max-number-of-ess`: `mrcoven94-27` (`TD(4, 35)` `1.497514351726`), `#736 (mrcoven94-10)`, `#693 (mrcoven94-9)`, [#637 (mrcoven94-8)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/637), [#627 (mrcoven94-7)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/627), [#613 (mrcoven94-6)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/613), [#605 (mrcoven94-5)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/605), [#592 (mrcoven94-4)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/592), [#572 (mrcoven94-3)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/572), [#483 (mrcoven94-2)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/483), [#462 (mrcoven94-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/462), and [#454](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/454), alongside [#684 (darbybailey-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/684), [#445 (Nyovelt-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/445), [#420 (TheBeems-3)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/420), `#380` and `#350` by TheBeems, [#272](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/272), [#53 (jaykobdetar-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/53), and `woud420`. The twelve-cell double-adjustment face construction draws on `@brownjasonlee` (desk `#7250` and `#7258`).

Foundational mathematical credit goes to Haigh (1988, 1989), Vickers–Cannings (1988), Bomze (1992), Broom–Cannings–Vickers (1993), and Bomze–Schachinger–Ullrich (2016, 2018) for the maximum ESS problem and partnership-game framework; Kirchhoff (1847) for the Matrix-Tree and Transfer-Current theorems; Austin (1960) and Lewis (1999) for exact complete-multipartite spanning-tree enumeration; and Efron (1965) / Hoggar (1974) for log-concavity preservation and conditional monotonicity.

## Mathematical Upgrades Over `mrcoven94-27`

Keeping the exact $\mathrm{TD}(4, 35)$ incidence design ($M = 35$, $N = 140$, $B = 1225$, $R = 139$, $K = 64$, `PARTS = 2`, `LOCAL = 784,000`, `RANK = 785,368`, `N_DIM = 2,195,200`, `L = 8,780,800`), this certificate introduces five structural and analytic upgrades plus two core mathematical rigor tightenings, all verified in pure Python 3.12 exact integer/`Fraction` arithmetic:

1. **New `E + Q` Twelve-Cell $z$-Even Face Family (`23,616` New Faces)**:
   - `cat()` collects the $z$-even $12$-cell faces `Q_FACE[m]` across coprime shift pairs $(s_i, s_j)$ with $\gcd(|s_i|, |s_j|) = 1$ (counts `3456, 8352, 8352, 3456` for $m \in \{-12, -4, 4, 12\}$), verified disjoint from `DOUBLE`, `F2`, `PJ_43`, and `PJ_ODD`, closed under both `sw` and `flip` while preserving canonical tangent planes, and satisfying `ev <= 688`, `|uA| + |u6| <= 22`, and `uA^2 + u6^2 <= 260`.
   - `moments(ls, "Q")` certifies $h \le 33$, $u^2 \le 82$, $z^2 \le 21$, $100|\mu|^2 \le 434 n^2$; `eq_check(cats)` certifies exact $2\times 2$ minor bound $\le 10$ across all valid `E + Q` pairs.
   - Incorporating `c20_EQ = cost_envelope(50, 159, 2, 2, 67, 12/100, 144/1000)` at weight $18/10000$ raises the $2$-edge line factors to `inc_fac = 1033336/1000000` (`inc_log = 32791/10^6`) and `dis_fac = 1050359/1000000` (`dis_log = 49131/10^6`), wired directly into `options()` and exercised by an explicit full-rank **Witness #5** (`E + Q` at $m = -4$ on line $0$, `643` active cells) in `check_witnesses()`.

2. **Expanded $a = 2$ Auxiliary Line Options (`P+F+AUX`, `E+H+F+AUX`, `3E+AUX`)**:
   - Both `weight(..., aux=...)` and `options(..., aux=...)` now include `P+F+AUX`, `E+H+F+AUX`, and `3E+AUX` on $2$-edge and $1$-edge+wide lines (including `split_pair`).
   - Exact enumeration verifies that `E(wm)` shares the exact $1{:}1{:}1$ ($3$-wide) and $1{:}2$ ($4$-wide) slope-ratio distributions of `F(wm)`, leaving `exact_lam_L` unchanged.
   - This lifts the $a = 2$ auxiliary line ratio from `0.905` to `0.9668` (`9668/10000 * exp_lo(aux_ex_2) >= 9549/10000`, `9832/10000 * exp_lo(aux_ex_1) >= 9814/10000`), cutting the $a = 2$ auxiliary net shortfall from `680/10000` to `79/10000` (`aux_short_1 = 186/10000`, `aux_short_2 = 79/10000`, `step_2e = 0.000400`).

3. **Tilted Plain-Line Decay $c_{\mathrm{plain}, t}$ (`DIV = 6000`) & Tighter `tails()` (`bv = 180`)**:
   - `extra_balance()` proves the exact involution $(z, \operatorname{cyc}_{\min}(u), \mathrm{ev}) \leftrightarrow (-z, \operatorname{cyc}_{\min}(-u), \mathrm{ev})$ on all $103{,}680$ $E$-grids, showing that the tilted characteristic function $e^{-it}\Phi_{E,\mathrm{tilt}}(t, \theta)$ is purely real and strictly positive on $|t| \le 0.14$, $\|\theta_g\|_2^2 \le \frac{3}{2}\mathrm{cut}$ ($\mathrm{cut} = 0.0046$).
   - At `DIV = 6000` (`r_near = 0.9894`, `r_max = 1.0019`, `r_far = 0.964`, `alpha = 0.9956`, `b_val = 178`), this certifies $c_{E,\mathrm{tilt}} \ge 7.9$ (`c_plain_t = r_eff * c(0) + 79/10`) and lowers the 2D HV `cap` from `350.80 KB` to `350.33 KB`, while upgrading `tails()` to `bv = 180` cuts the tail error by roughly $10\times$.

4. **Analytic 3D Gaussian Core & Expanded Forest Lemmas (`certify_td35_lemmas()`)**:
   - Expands the certified forest horizon to `K_MAX = 22`, `J_MAX = 104`, `S_MAX = 58`, `L_GIANT_MIN = 36`, `J_STEP = 8` (`J_BINS = 14`), with `HBOUND = 1000000 * RANK**2 * 24**K_MAX`.
   - Tightens Step 2A (`C_FAR = 0.137`, `C_NEAR = 0.1400` for $L \ge 10$) and Step 2B (4-tier near Re/Im saddlepoint bounds, `L_3A_MAX = 14`).
   - Replaces coarse core shells on $r \in [0, 0.58]$ with an **analytic 3D Gaussian core** (`L_AN_GAUSS = 14`) plus $16$ radial shells on $[0.58, 2.20]$ and memoized $\Sigma_{\mathrm{hi}}$ lookup, producing exact $j$-binned lower ratios `R_lo[jb][k][k1][st]` and unclamped upper ratios `R_hi[jb][k][st]`, paired with per-$i$ Bayes factors `bf_single_i/bf_sum_i`, $\Delta \in \{4, \dots, 20\}$, and Step 4 Kirchhoff `i >= 36/44` with `R_max_b4` and `inc_12 = 32791e6`, `dis_12 = 49131e6`.

5. **Sharper Forest Summation & Two Core Rigor Improvements (`forest_bonus()`)**:
   - Extends exact `(sign, v2, v3, v5)` non-singularity probabilities `exact_lam_L` through $L = 8$, uses uncapped `get_att_int` ($L = 1, 2$ exact plus uncapped `f3cr`, `f4crr`, `f4ccr`), and applies exact symbolically-verified $2$-peel attachment constants `c1_2p_lo[i][L]` ($L$ for `3CR`/`4CRR` at $L \ge 2$, $L^2$ for `4CCR` at $L \ge 3$).
   - **Rigor Improvement A (Exact Remainder Size $r_D$)**: `H_l_lo[L][r] = g_line_lo_td(r, L, r_D, 0)` passes the exact non-giant remainder $r_D = (N - L) - r$ for every $(L, r)$, eliminating the $r_D = 0$ approximation when $r < N - L$.
   - **Rigor Improvement B (Elementary Multi-$\Delta$ Union-Bound Tangent `v_b`)**: For any forest event $S'$ and concentration box $B$ with tail $\mathbb{P}(B^c) \le t_b$, `v_b` uses the purely elementary union-bound inequalities $\mathbb{P}(S' \cap B) \ge p_a - t_b$ and $\mathbb{E}[\mathbf{1}_{S'}\mathbf{1}_B D] \ge c_0(m_0 - \mathrm{left}\cdot t_b) + c_1(m_1 - 2(\mathrm{left} - k_{\mathrm{rem}})t_b)$ across four Pareto $\Delta$-buckets ($\Delta \in \{4, \dots, 20\}$), requiring **zero** Schur-concavity or independence assumptions between $S'$ and $B$.

## Matrix Construction and Witnesses

The $N = 140$ points are partitioned into $P_p = \{35p, \dots, 35p + 34\}$ ($p \in \{0, 1, 2, 3\}$) with $B = 1225$ sorted lines

$$
L_{a,b} = \bigl(a,\; 35 + b,\; 70 + (a + b) \bmod 35,\; 105 + (a + 2b) \bmod 35\bigr),\qquad (a, b) \in (\mathbb{Z}/35\mathbb{Z})^2,
$$

each group holding $K = 64$ slots of $4\times 7$ grids (`N_DIM = 2,195,200`, `L = 8,780,800`, `LOCAL = 784,000`, `RANK = 785,368`, `PARTS = 2`, $n_0 = 613$, $n_1 = 612$). `run.py` certifies `uniform_certificate()`, runs the full exact proof in `count(cats)`, exercises the lazy generator `first = next(supports(cats))` (verifying `RANK = 785,368` active cells), and verifies five explicit full-rank witnesses in `check_witnesses()`: `F2`, simultaneous `PJ_43`+`PJ_ODD` on Part 0, a cross-part `SPECIAL` 2-cycle ($\det([[1,-1],[1,1]]) = 2 \neq 0$), a non-collinear full-slope `3-E` triple, and a 2-slot `E + Q` line at $m = -4$.

## Execution, Independent Audit, and Offline Docker Verification

Run `python3 -I run.py` under Python 3.12 (pure stdlib only: `collections`, `fractions`, `itertools`, `math`, `operator`; **zero** floating-point or complex literals and **zero** `float()`/`complex()` calls). The script rejects `-O`/`-OO` (`if not __debug__: raise SystemExit(1)` with `0 B` stdout/stderr) and prints:

```json
{"interval": ["1.497514400044", "2"]}
```

Verification summary:
- **Staged file integrity & AST purity**:
  - `run.py`: `337,249 B`, SHA-256 `d839c5342459639097efb22848438d43b58715d9e605e9b67b42102137c42e8d`; `0` float/complex literals, `0` `float()`/`complex()` calls, stdlib imports `['collections', 'fractions', 'itertools', 'math', 'operator']`.
  - `claim.json`: `38 B`, SHA-256 `6e3b0515cb9b8eb0ab6265ee6484505864c65d5bbe26f237eded1851eaa04cc4`.
  - 400-digit `Decimal` verification confirms $N_*^{1/n} > 1.497514400044$ (margin $+1.041\times 10^{-318}$).
- **Independent zero-assumption numerical & symbolic audit**:
  - Tilted $\Phi_E$ at `DIV = 6000`: $\max|\operatorname{Im}\Phi_{E,\mathrm{tilt}}| = 3.47\times 10^{-18}$, $\max(\operatorname{Re}\Phi_{E,\mathrm{tilt}} - e^{-7.9 t^2}) = +2.42\times 10^{-14}$.
  - `C_NEAR = 0.1400` verified over dense 1001-point grid on $[0, 2.0]$ for every $L = 10..140$: $\max(|\varphi_L| - \text{bound}) = -2.000\times 10^{-8}$.
  - Exact zero-aliasing $36^3$ 3D DFT (`P_140_fft / P_140_exact = 0.99999999999997`): all $8$ diverse test forests spanning every state `st = 0..4` and `j = 12..88` strictly satisfy $R_{\mathrm{lo}} \le R_{\mathrm{exact}} \le R_{\mathrm{hi}}$.
  - All five $2$-peel attachment polynomial identities verified symbolically to zero remainder.
- **Official offline 1-CPU Docker verification** (`lts-biology-run:ba0c7bb96b07`, `--network none --cpus 1 --memory 2g --memory-swap 2g --pids-limit 128 --read-only --tmpfs /tmp:size=256m --cap-drop ALL --security-opt no-new-privileges`, mounting only `run.py:ro`):
  - `-O` and `-OO`: both exit `1` with `0 B` stdout/stderr.
  - Bare standalone Run 1: exit `0`, **`202.22 s`** wall, `38 B` stdout byte-identical to `claim.json`, `0 B` stderr.
  - Bare standalone Run 2: exit `0`, **`178.56 s`** wall, `38 B` stdout byte-identical to Run 1 and `claim.json`, `0 B` stderr.
  - In-container Linux `getrusage` profile: **`152.09 s` user**, **`1.00 s` sys** (**`153.09 s` total CPU**), **`163.15 s` inner wall** (`164.56 s` outer wall), **`255,800 KiB` (`249.80 MiB`) peak Linux RSS**.

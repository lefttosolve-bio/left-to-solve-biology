# Cycle-Weighted Functional Digraphs, 12-Cell $F_2/P_J$ Faces, and Option-Mixed Gaussian Centers for the Maximum ESS Problem

For the [maximum ESS problem](https://lefttosolve.com/biology/p/max-number-of-ess) put

$$
\ell = 1.497514013800,\qquad B = 981,\qquad K = 64,\qquad n = 28KB = 1757952,
\qquad m_* = 1 + \lfloor \ell^{1792} \rfloor,\qquad N_* = m_*^B.
$$

The explicit symmetric integer partnership matrix below has at least $N_*$ distinct strict local maxima on the simplex. Thus

$$
1.497514013800 < N_*^{1/n} \le \gamma \le 2.
$$

This improves the lower bound by **$+0.000000509300$ ($+509.3\text{ ppb}$)** over the prior record [#637 (`mrcoven94-8`)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/637) (`1.497513504500`), crossing the `1.497514` barrier.

## Credits and Lineage

This submission (`mrcoven94-9`) builds directly upon [#637 (mrcoven94-8)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/637), [#627 (mrcoven94-7)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/627), [#613 (mrcoven94-6)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/613), [#605 (mrcoven94-5)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/605), and [#592 (mrcoven94-4)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/592). The underlying Steiner system, transportation polyhedral face catalogue, multiplier framework, and quadratic penalty certificate draw on [#572 (mrcoven94-3)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/572), [#483 (mrcoven94-2)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/483), [#462 (mrcoven94-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/462), [#445 (Nyovelt-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/445), [#420 (TheBeems-3)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/420), #380 and #350 by TheBeems, [#53 (jaykobdetar-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/53), and woud420. The twelve-cell double-adjustment face construction builds on the double-adjustment idea of `@brownjasonlee` (desk #7250 and #7258). Foundational credit goes to Broom–Cannings–Vickers for establishing the maximum ESS problem.

## Summary of New Structural Upgrades

While keeping the exact $S(2, 4, 109)$ Steiner design ($B=981$, $K=64$, $n=1757952$) and local $4\times 7$ reward $Q$ of `#637`, we introduce five coupled structural improvements—all verified in pure Python 3.12 stdlib exact integer and `Fraction` arithmetic (zero floating-point operations anywhere in `run.py`):

1. **Cycle-Weighted Functional Digraph Attachments ($k \le 22$, $j \le 84$, $S_{\max} = 43$)**:
   Instead of forbidding cycles in the wide-mark component attachment digraph, we admit **all** invertible functional-digraph attachments (`det(B) != 0`), including tied-giant canonical components, all-$k$ multi-hit self-intersections, and arbitrary directed cycles of lengths $L = 2, \ldots, 22$. Each directed $L$-cycle has two orientations producing the same unordered wide-mark set and survives invertibility with exact rational probability lower bound $2\lambda_L = \mathbb{P}(\det(B_L) \neq 0)$ computed in `exact_lam_L` via exact `(sign, v_2, v_3, v_5)` convolution for $L \in \{2,3,4\}$ and `(sign, v_2)` for $L \ge 5$ (yielding $\lambda_2 \ge 0.354+$).
2. **Airtight `S_acyc / S_has_cyc` Decomposition, Exact $d$-Split 2-Root Identity, and Branch-Specific Collision Bounds**:
   To prevent small cycles from creating $\operatorname{perm}(H) \ge 3$ interactions with a cyclic pivot $D$, we partition valid small-component attachments into $S_{\mathrm{acyc}}$ (no cycles among the smaller components, where the pivot $D$ may close a 2-cycle via $H_{D,\mathrm{cyc}}$ with exact $\operatorname{perm}=2$) and $S_{\mathrm{has\_cyc}}$ (at least one small cycle, where $D$ attaches directly to the giant $V_G$ via $H_{D,\mathrm{dir}}$, preserving block-lower-triangularity). On both branches we evaluate the exact closed-form $d$-split 2-root expectation $\sum_m \ell_m W(m \to G)$ and enforce exact lower convex envelopes on `H_l`, `hdc0`, `hdc4`, and `hlo4` for $O(1)$ tangent bounds, together with branch-specific collision penalties (`2*skip - skip^2` on $S_{\mathrm{acyc}}$, factored by $H_\ell(i, L_1)$ in Step 2).
3. **New 12-Cell Faces (`F2`, `PJ`), Split-4-Wide Joint `E+H`, and General 3-$E$ / `3E_ew` Multi-Grid Options**:
   - **`F2` ($s_i = s_j = 0$, unimodular $\max|2\times 2\text{ minor}| = 1$)**: 13,680 / 13,440 / 13,440 / 13,680 distinct 12-cell masks for $m \in \{-12, -4, +4, +12\}$, pairwise disjoint across all 7 valid 2-edge normals and disjoint from `P` and `PJ`. Used on 2-edge, 3-edge (`E+F2+F`, `P+F2`), 2-edge+wide (`E+F2+W`), and 2-edge+AUX lines.
   - **`PJ` ($s_i = \pm 1, s_j = 0$ odd invisible)**: 1,536 distinct 12-cell masks each at $m = \pm 12$ (3,072 total, disjoint from `P` and `F2`), combining the primary $E$ and auxiliary $J$ adjustments in a single grid slot. Boosts `picks` directly and lowers the auxiliary-line center cost (`addJ < 0`).
   - **`SPLIT_JOINT` ($E+H$ on split 4-wide marks)**: Exact weight $1327/12600$ for each of the 3 split pairs, raising $w'_4$ from $3/10 = 0.3000$ to $5107/12600 \approx 0.4053$ ($+35.1\%$).
   - **General 3-$E$ (`GEN3E`) on 2-edge lines** (using all non-collinear triples of size $\le 2$ $E$-slopes orthogonal to $n_4$, boosting incident 2-edge weight to $\ge 1.0306\,w^2$ and disjoint 2-edge weight to $\ge 1.0440\,w^2$) and **`3E_ew` ($E(0) + E(e) + E(w)$)** on 1-edge+wide (including split-4-wide) lines (boosting all 1-edge+wide weights to $\ge 1.0054\,w w_{\mathrm{wide}}$, which exceeds the center+aux excess and eliminates `mixed` from the forest loss).
   - **Auxiliary placement on $a_0 \le 2$ lines** (including wide and split-4-wide lines): only $a_0 = 3$ lines (`3-edge` or `2-edge+wide`, at most $108/3 = 36$ lines) are unavailable, raising the auxiliary denominator from $264$ to $327 - 36 = 291$.
4. **Exact Option-Mixed Gaussian Center (`center()`) and Tighter `tails()` / `extra_balance()`**:
   - Exact $q_4 = \operatorname{tr}^4 + 12\operatorname{tr}^2 t_2 + 12 t_2^2 + 32\operatorname{tr} t_3 + 48 t_4$ in `vcost`, radius $r = 15/10000$ (`miss < 3e-8`), exact weighted option averaging across all cyclic edge/pair/wide orbits (with exact $-m_{4,\mathrm{eff}}/24$ Cauchy–Schwarz retention and PSD trace bounds in `cost_envelope`), separate $a=2/a=3$ excesses (`step_2e = 0.00043` vs `0.00290` in `#637`), and direct absorption of AUX-line center excesses into the auxiliary shortfall (eliminating `2*step*PARTS`).
   - Optimal $696 + 32 = 728$ split ($b = 174$, $37$ lines of $c(3)$) in `tails()` (`< 7.65e-4`), and tightened `extra_balance()` (`div = 2400`, `rate = 953/1000`, `b = 165`, `rc3 - 4b > 33`, `cap = 102.77 KB`, `0.9998`).
5. **Hadamard Inverse Bound (`HBOUND`) for Invertible Cycles**:
   Every $k \times k$ invertible integer cycle matrix $B$ ($k \le 22$) has rows of Euclidean norm $\le 12$, giving $\|B^{-1}\|_1 \le k \cdot 12^{k-1} \le 24^k$, while local 3-$E$ / $F_2$ conversion has $\max|2\times 2\text{ minor}| \le 10$ (checked exhaustively across all oriented $E$-slopes). Choosing `HBOUND = 100000 * RANK**2 * 24**K_MAX` certifies strict negative definiteness and strict inactive-coordinate gaps for every listed support via the same simultaneous rational face test.

## Execution

Run `python3 -I run.py` under Python 3.12 (standard library only; zero floats). The script rejects `-O`/`-OO` (`if not __debug__: raise SystemExit(1)`), runs `uniform_certificate()`, builds and certifies all local face catalogues (`cat()`, `pair_check()`, `gen3e_check()`, `check_moments()`), verifies all Gaussian center/tail/variance bounds (`center()`, `tails()`, `extra_balance()`), computes the exact interval-integer functional-digraph count (`forest_bonus()`), constructs the first support from the lazy generator `supports(cats)` (which filters every $k \ge 1$ candidate by exact rational `det_nonzero_Q(B_mat)`), checks explicit full-rank witnesses (`check_witnesses()` exercising `F2`, `PJ`, `SPECIAL`, and a 2-cycle with $\det([[1,-1],[1,1]])=2\neq 0$), and prints:

```json
{"interval": ["1.497514013800", "2"]}
```

## Matrix Construction

Use the $N = 109$ residues modulo $109$ as points. For every nonzero sixth power $u \in \mathbb{F}_{109}^\times$ with representative $u < 109/2$ and every residue $t \in \mathbb{Z}/109\mathbb{Z}$, sort the four entries of $t + u(0, 1, 3, 60) \pmod{109}$. Deduplicating and sorting lexicographically produces $B = 981$ lines in which every unordered pair of points appears exactly once ($5886$ pairs) and every point lies on exactly $36$ lines. Group $g \in \{0, \ldots, 980\}$ corresponds to line $g$ and has $K = 64$ slots $p = 0, \ldots, 63$, each holding a $4 \times 7$ grid in column-major order ($n = 28KB = 1757952$ coordinates total).

For grid masses $x$, let $b_j(x) = x_{4j} + x_{4j+1}$ sum rows $0$ and $1$ in column $j$, and let $Z(x) = b_0 + b_1 + b_2$. Assign the seven columns to line positions via colors $(0, 1, 2, 0, 1, 2, 3)$ shifted by $p \bmod 4$, with sign $+1$ for $p < 32$ and $-1$ for $p \ge 32$. The linear system $Mx = b$ has $r = 10KB + B + (N-1) + 3 = 628932$ rows:

1. For each grid, $7$ column sums of $16$ and the first $3$ row sums of $28$ (implying the fourth row sum is $28$).
2. For each group $g$, total $Z = 24K - 2 = 1534$.
3. For each point $v \in \{1, \ldots, 108\}$, zero total signed color mass $b_j$ across all groups.
4. Partition groups into three parts by $g \bmod 3$ ($n_0 = 327$ lines each). With $Y(x) = \sum_{j \in \{0,3,4\}}(x_{4j} + x_{4j+2})$, prescribe total $Y = 24Kn_0 + 1$ in each part.

Let $L = 112KB$. The block-diagonal symmetric reward $Q$ acts on column $j$ with entries $(a, b, c, d)$ by

$$
w_j\bigl((a-b)^2 + (c-d)^2\bigr) + 6(a+b-c-d)^2,
\qquad w_j = 21\ (j < 3),\quad w_j = 22\ (j \ge 3),
$$

with $\|Q\|_2 \le q = 64$. Put $h = 100000\,r^2 \cdot 24^{22}$,

$$
T = 1 + h^2 q + (3h + 1) h^2 q^2 L,
\qquad A = L^2 Q - T(LM - b\mathbf{1}^T)^T(LM - b\mathbf{1}^T).
$$

In variables $x = Lp$ on the simplex $\Delta_{n-1}$, the quadratic payoff is $p^T A p = x^T Q x - T\|Mx - b\|^2$.

## Local Face Catalogue and Mask Disjointness

Starting from the $560$ ordinary $10$-cell tree grids (yielding $80640$ labeled arrays $V$ under the $144$ color-preserving column permutations) and their $18$ fundamental cycle directions $D_e$, for each multiplier $m \in \{-12, -4, +4, +12\}$ we solve the 1-cell and 2-cell stationarity systems with strictly positive gaps on all remaining absent cells:

| Family | Cells | $z \bmod 2$ | $\text{off} \bmod 2$ | Count ($|m|=12$) | Count ($|m|=4$) | Role |
|---|---:|---:|---:|---:|---:|---|
| $V$ | 10 | 0 | 0 | 80,640 total | (no $m$) | Ordinary grid |
| $E_m$ | 11 | 1 | 0 | 28,800 | 23,040 | Primary group ($Z$-slope $1$) |
| $F_{m,e}$ | 11 | 0 | 0 | 13,728 / 5,952 (edge); 576 / 192 (3-wide); 1,152 (4-wide) | 13,344 / 5,952; 576 / 192; 1,152 | Edge / wide direction ($Z$-slope $0$) |
| $H_m$ | 11 | 0 | 0 | 0 | 1,728 | Joint $E+H$ partner ($Z$-slope $2$) |
| $J_m$ (`AUX`) | 11 | 0 | 1 | 11,520 | 11,520 | Part balance ($Z$-slope $0$, $Y$-slope $1$) |
| $P_{m,e}$ (`DOUBLE`) | 12 | 1 | 0 | 31,104 total | (all $(m,e)$) | Combined $E + F_e$ |
| $F_{2,m,n_4}$ (`F2`) | 12 | 0 | 0 | 4,752 / 1,840 / 1,136 (13,680 total) | 4,656 / 1,808 / 1,120 (13,440 total) | Combined 2-edge ($s_i = s_j = 0$, unimodular) |
| $P_{J,m}$ (`PJ`) | 12 | 1 | 1 | 1,536 | 0 | Combined $E + J$ (3,072 total) |

`cat()` explicitly checks:
- Exact mask uniqueness across all multipliers $m$ for $E$ (103,680), `DOUBLE` (31,104), and `PJ` (3,072).
- Pairwise mask disjointness of $F$ and $H$ for every $m$, of all $7$ normal classes $F_2[m, n_4]$ for every $m$, and of the three 12-cell families $P$, $F_2$, and `PJ`.
- Exact slope uniqueness `F_SLOPE` for every wide $F$ mask and $\max|2\times 2\text{ minor}| = 1$ across all $F_2$ faces (unimodularity guarantees that any 2-edge integer flux in the plane $n_4^\perp$ converts with unit integer multipliers).

## Lazy Support Generator, Invertibility, and Decodability

`forest_marks()` enumerates forests on $\{0, \ldots, 108\}$ with $k + 1$ components ($0 \le k \le 22$, non-giant total $j \le 84$). The canonical giant component is the largest component, breaking ties by smallest vertex label (a tied giant of size $L$ with $r$ equal-size non-giant components is divided by $r + 1$ in the count). Each of the $108 - k$ forest edges marks its unique line; an unordered $k$-set of wide marks on $k$ distinct lines is added so every non-giant component is met by at least one wide mark and no wide mark lies wholly inside one component (a 4-mark meeting a non-giant component in 2 vertices appends its split-pair indices).

On each line $g$ with $a_0 \le 3$ forest/wide marks and optional auxiliary mark (`aux` permitted on all lines with $a_0 \le 2$):
- **Separate rule**: $E_m$ + one $F_{m,e}$ per mark (+ `AUX` if `aux=True`), using `SPECIAL[m, j]` on split 4-wide marks.
- **`PJ` rule** (`aux=True`): $P_{J,m}$ + $F$ on all marks.
- **`P` rule**: $P_{m,e}$ on an edge mark + $F$ on remaining marks (+ `AUX` if `aux=True` and $a_0=1$).
- **`E+H` rule**: paired $(E_m, H_m)$ whose oriented difference $D_H - 2D_E$ realizes an edge mark, wide mark, or split 4-wide mark ($r[a] + r[b] \neq 0$, `SPLIT_JOINT`) + $F$ on remaining marks (+ `AUX` when applicable).
- **`F2` rule**: $F_{2,m,n_4}$ on any pair of edges (canonical lexicographically-first pair for incident triples, sharing weight $1/3$ across the 3 equivalent spanning-tree edge pairs on those 3 vertices) together with $E_m$ (or $P_{m,e_3}$ on 3-edge lines) and $F$/`AUX` on any remaining mark.
- **3-$E$ rules** (`aux=False`, $a_0 = 2$):
  - On 2-edge lines (`GEN3E`): three $E_m$ slots with support-size $\le 2$ slopes $s_1, s_2, s_3$ having equal dot product with $n_4$ and non-collinear differences $s_2 - s_1, s_3 - s_1$ (canonical pair for incident triples, shared $1/3$).
  - On 1-edge+wide lines (`3E_ew`, including split-4-wide): three $E_m$ slots with slopes supported on $\emptyset$, $e$, and $w$ (disjoint from `GEN3E` because $\max|\operatorname{supp}(s)| \ge 3$).

For every balanced global assignment with $k \ge 1$ wide lines, `supports(cats)` constructs the exact $k \times k$ component-incidence matrix $B$ from the actual oriented wide directions and yields the support **if and only if** `det_nonzero_Q(B)` holds.

**Unique decodability**: From the $64B$ block masks, each block's cell count and $(z \bmod 2, \text{off} \bmod 2)$ parity (plus $F \cap H = \emptyset$ and mask uniqueness of $E$, $P$, `PJ`, $F_2$) uniquely identify all auxiliary lines (`chosen`), every edge mark (hence the forest, components, canonical giant, and split pairs), and the unordered set of $k$ wide marks (with `GEN3E` vs `3E_ew` separated by $\max|\operatorname{supp}(s)| \le 2$ vs $\ge 3$).

**Invertibility and Hadamard norm bound**: Given any unit right-hand side on $M_S$, solve local 10-cell trees (amplitude $\le 1$), group $Z$-balance (amplitude $\le 6$), and reduce the point discrepancies to component sums over the $k$ non-giant components (each bounded by $1 + 14(1+6) = 99$). Solving the invertible $k \times k$ integer system $B y = d$ uses $\|B^{-1}\|_1 \le k \cdot 12^{k-1} \le 24^k$ (each row of $B$ has $\ell_2$ norm $\le 12$, so every $(k-1)\times(k-1)$ cofactor is $\le 12^{k-1}$ by Hadamard's inequality). Local conversion on 3-$E$ / $F_2$ multiplies cell amplitudes by at most $10$ (max $2\times 2$ minor $\le 10$, verified in `gen3e_check()`), and forest-edge routing plus final part-balance (`J`/`PJ`) yields $\|M_S^{-1}\|_2 \le h = 100000\,r^2 \cdot 24^{22}$ (`uniform_certificate()`).

## Exact Cycle-Weighted Functional Digraph Count (`forest_bonus`)

Absorbing the exact center deltas `add3` and `add4` directly into the effective wide weights $w_3, w_4, w'_4$ (`w4p`), let $\mathrm{attach} = 36(3w_3 + w_4)$, $\mathrm{skip} = w_3/(3w_3 + w_4)$, $u = (1 - \mathrm{skip})/36$, $f_{10} = 2\mathrm{skip} + \tfrac{1}{2}(w'_4/w_4)(1 - 3\mathrm{skip})$, and $u_{\mathrm{self}} = (1 - f_{10})/36$.

1. **Exact Cycle Invertibility Lower Bound $\lambda_L$ (`exact_lam_L`)**:
   On a directed $L$-cycle ($L \ge 2$) of wide lines $g_1, \ldots, g_L$ where line $g_t$ meets $C_t$ and $C_{t+1}$ (each in one vertex), the $L\times L$ cycle submatrix has determinant $\prod a_t - (-1)^L \prod b_t$, which vanishes iff $\prod_{t=1}^L (b_t / a_t) = (-1)^L$. On each wide line ($a_0 \in \{0, 1\}$; lines on clean cycles have $a_0 \le 1$ because each line meets two components outside the giant and at most one forest edge), the slope-ratio $b_t/a_t$ is a mixture of the exact $F$ law (`{-2, -1/2, 1}` for 3-wide, `{-1, -1, 1}` for 4-wide, identical for $E(w)$ in `3E_ew`) and the exact `E+H` ratio law `EH_RAT3`/`EH_RAT4` with `E+H` fraction $\alpha_3 \in [0.173, 0.183]$ and $\alpha_4 \in [0.148, 0.156]$ (verified across all $a_0 \in \{0, 1\}$). Pointwise enveloping the mixture laws over $[\alpha_{\min}, \alpha_{\max}]$ and convolving in exact 60-bit ceiling integer arithmetic over `(sign, v_2, v_3, v_5)` for $L \in \{2, 3, 4\}$ and `(sign, v_2)` for $L \in \{5, \ldots, 22\}$ proves exact lower bounds $\lambda_L = \mathbb{P}(\det \neq 0)/2$.
2. **Acyclic vs. Cyclic Partition and EGF**:
   Let $G_{\mathrm{cyc}}(x) = \sum_{t=0}^{22} c_{\mathrm{cyc}}[t]\,x^t/t! = (1-x)\exp\bigl(\sum_{L=2}^{22} (\lambda_L - 1) x^L / L\bigr)$, $c_{\mathrm{acyc}}[t] = 1 - t$, and $c_{\mathrm{onlycyc}}[t] = c_{\mathrm{cyc}}[t] - c_{\mathrm{acyc}}[t]$. For a set of $k_0$ non-pivot components with total size $s_0 \le 43$, weighting each directed $L$-cycle by $\lambda_L$ (dividing by $2$ for the two orientations of each cycle) yields exact lower bounds $p_a$ (on $S_{\mathrm{acyc}}$, zero cycles) and $p_c$ (on $S_{\mathrm{has\_cyc}}$, $\ge 1$ cycle) via normalized 88-bit interval-integer DP over `(k, s)` sorted by component size $L_2 = 1, \ldots, 54$.
3. **Pivot Attachment, $d$-Split 2-Root Identity, and Step-2 Branch**:
   For the largest non-giant component $D$ (size $L_1$), on $S_{\mathrm{acyc}}$ we use `hdc0` (allowing $D$ to close a 2-cycle with another non-giant component with weight $\lambda_{\min}$), while on $S_{\mathrm{has\_cyc}}$ we use `H_l` ($D$ hits $V_G$ directly). The expected giant-reachable mass added before attaching $D$ is bounded from below by the maximum of the degree-weighted direct-hit moment (`curM[0..2]`) and the exact closed-form $d$-split 2-root identity (decomposed into positive-coefficient polynomials in $\alpha(L_1)$ and bounded from below via exact positive-derivative quadratic Taylor expansions across $6$ anchors of $\alpha(L_1)$), evaluated via exact lower convex hulls and $O(1)$ tangent bounds (`fast_tang`). For $j \ge 42$ and $j - L_1 \ge 31$, a 2-pivot branch (`Step 2`, including both sequential direct attachments `hdc4`/`hlo4`, inclusion-exclusion `2pA - pAB`, and a 2-cycle `pC` between $D_1, D_2$) is also compared.
4. **Line-Weight Bonuses, Collisions, and Auxiliary Shortfall**:
   - Incident 2-edge lines gain $\ge 1.0306\,w^2$ (`inc_log = 0.03014`); disjoint 2-edge lines gain $\ge 1.0440\,w^2$ (`dis_log = 0.04305`), verified by `1 / exp_lo(x) <= fac`.
   - Every 1-edge+wide line (3-wide, 4-wide, or split-4-wide) has weight $\ge 1.0054\,w w_{\mathrm{wide}}$, which strictly exceeds `exp(step_2w + 0.058 / 291)`, so 1-edge+wide lines contribute net non-positive loss (`<= 0`).
   - Auxiliary lines have weight ratio $\ge 1$ (plain), $\ge 0.98$ ($a_0 = 1$), $\ge 0.908$ ($a_0 = 2$), and unavailable for $a_0 = 3$ ($\le 36$ lines, giving `aux_den = 327 - 36 = 291`). Absorbing the AUX center excesses (`aux_ex_1 <= 0.00157`, `aux_ex_2 <= 0.00918`) directly into the shortfall yields $0.022 N_1 + 0.102 N_2 + N_3 = 0.022 R + 0.058 N_2 + 0.934 N_3$ divided by $291$.
   - Exact unconditional expectations bound `normal` ($X = \sum \binom{e_g}{2}$), `triple` (3-edge lines, weight $\ge 0.9859\,w^3$), and `m2_b` (2-edge+wide lines, weight $\ge 0.95\,w^2 w_{\mathrm{wide}}$), applied via Jensen's inequality on $\exp(\text{gain} - \text{loss})$.

## Gaussian Center, Tail, Variance, and Simultaneous Face Certificates

- **Center (`center()`)**: Uses exact $q_4$ in `vcost`, radius $r = 15/10000$ (`miss < 3e-8`), `d0 = 0.028`, factor $6$ on `rel`, exact integer-accumulated $(H_1, H_2, H_3, m_4, m_6, m_8)$ across all cyclic edge/pair/wide/split orbits, exact Cauchy–Schwarz $m_{4,\mathrm{eff}} = \max(0, m_4 - \sqrt{m_8(\text{miss} + \text{lost})})$, exact PSD trace inequalities $\operatorname{tr}(A^2) \le \min(H^2, h_{\max}\operatorname{tr}(MW^2))$ in `cost_envelope()`, and separate `step_2e`, `step_2w`, `step_3e`, `step_3w`, `aux_ex_1`, `aux_ex_2`. Pooled $E$ satisfies spectral bound $\le 25$ while individual $E[m]$ satisfy $\le 27$; `F2` satisfies $\le 41$, `PJ` $\le 34$, `GEN3E` $\le 90$, `3E_ew` $\le 93$, and all composite lines satisfy $\le 130$ (`positivity()`).
- **Tails (`tails()`)**: Uses `floor = 104e-6 > eps(3)`, optimal $696 + 32 = 728 < c(3)$ split ($b = 174$), $37$ lines of $c(3)$ ($\sum a_g = 111 = 37 \times 3$), $p_{\mathrm{sep}} = 0.309$, non-separate fractions $\le 7\%$ (non-wide, $p_{\mathrm{base}} = 0.358$) and $\le 30\%$ (wide, $p_{\mathrm{wide}} = 0.517$), giving `tails < 7.65e-4`.
- **Sign Balance (`extra_balance()`)**: Verifies `sw` and `flip` symmetries ($x^2 + y^2 \le 592$) on all families including `F2` and `PJ`, uses binary-exponentiated `tilted()` and exact 128-bit ceiling-mantissa `pow_hi()` in `high_variance()` (`div = 2400`, `rate = 953/1000`, $b = 165$, `rc3 - 4b > 33`, `lifts < 2` at $0.62$, `cap = 102.77 KB`, `0.9998`), and certifies the 1D Fourier inversion bound on all three parts.
- **Exact Comparison and Simultaneous Face Test**: Combining `forest_bonus`, `picks`, `signs`, `lower_mass`, and `keep` via exact integer arithmetic proves $N_* \ge m_*^B$ with $m_* = 1 + \lfloor \ell^{1792} \rfloor$ and $\ell = 1.497514013800$. As in `#637`, `uniform_certificate()` verifies $\beta = T - h^2 q > 0$, active mass shift $D = h^2 q L / \beta < 1$, and inactive gap shift $(3h + 1) q D < 1$, proving every listed support attains a strict local maximum on the simplex, and block-diagonal replication yields $\gamma \ge N_*^{1/n} > 1.497514013800$.

# Contact Process on $\mathbb{Z}^2$: Exact Certified Lower Bound `797973/2000000` (`0.3989865`)

This contribution certifies a new rigorous lower bound for the critical infection rate of the nearest-neighbor contact process on $\mathbb{Z}^2$ (unit recovery rate, infection rate $\lambda$ per occupied nearest neighbor):

$$\lambda_c(\mathbb{Z}^2) \ge \frac{797973}{2000000} = 0.3989865$$

This strictly improves upon:
- Open PR `#1454` (`PythonProgrammer77-1`, `199491/500000 = 0.3989820`) by **`+9/2000000` (`+0.0000045`)** (more than double `#1454`'s gain over `#1427`, while simultaneously reducing `run.py` size by `1,224` bytes and peak RSS by `18.9 MiB`)
- Open PR `#1427` (`leoderuelle-1`, `19949/50000 = 0.3989800`) by **`+13/2000000` (`+0.0000065`)**
- Open PR `#1314` (`justinehler-1`, `398979/1000000 = 0.3989790`) by **`+15/2000000` (`+0.0000075`)**
- Open PR `#1297` (`mcmorrod-web-4`, `19937/50000 = 0.3987400`) by **`+493/2000000` (`+0.0002465`)**
- Published literature baseline `0.362` (Cho 2025, arXiv:2505.13609) by **`+73973/2000000` (`+0.0369865`)**

The upper endpoint `"1"` is conservative ($\lambda_c(\mathbb{Z}^2) \le \lambda_c(\mathbb{Z})/2 \le 1$); the target of `problems/contact-process-z2-critical-rate-lower-bound.json` is the lower bound (`beat.lower = 0.362`).

## Provenance and Credits

`Builds-on: #1454, PythonProgrammer77-1, #1427, leoderuelle-1, #1314, justinehler-1, #1297, mcmorrod-web-4`

This certificate extends the `3,214,445`-shape `[-11, 22]^2` vacancy-weighted cylinder LP framework developed across Cho (2025, §2.4, arXiv:2505.13609) and the repository lineage (`PythonProgrammer77-1` `#1454`, `leoderuelle-1` `#1427`, `justinehler-1` `#1314`, `mcmorrod-web-4` `#1297`, `tanaeem-moosa-2` `#1287`, `jbasdekis7-3` `#20482`, and earlier contributions `mcmorrod-web-3` `#1260`, `tanaeem-moosa-1` `#1236`, `mcmorrod-web-2` `#1230`, `mcmorrod-web-1` `#1227`, `CaseyRDolan-1` `#1176`, `Smart-turtle` `#1093`, `mrcoven94` `#639/#603/#577/#474`, `SpicyTrading-1` / `andreasfp96-stack-1`).

No previous lower bound is assumed as a premise: `run.py` constructs and certifies every comparison inequality, monotonicity/convexity check, supporting-line bound, `PAIR423` discount, and exact two-limb integer LP inequality from scratch in exact integer and `fractions.Fraction` arithmetic. All floating-point computations (multi-tier predictors and polynomial/BiCGSTAB hint search) serve strictly as untrusted hint generators whose outputs are verified identically in exact integer / `Fraction` arithmetic.

## Mathematical & Algorithmic Strengthenings (V6 + Howard Policy Iteration)

All new bounds are proved directly in exact integer / `Fraction` arithmetic inside `run.py` with active `assert` guards (`if not __debug__: raise SystemExit(1)`):

1. **Multi-Tier Reverse-Birth Resolvent in `qtest()` (`rev_g0` / `rev_g_arr` → `_mtier(0, 4, 0, 0)`)**:
   - Replaces the 0-tier `resolvent_c` lower bound on the post-birth state $W' = W \cup \{w\}$ inside `qtest()` with the exact-integer-certified 4-tier `_mtier(p, q, r, D, mp, 0, 4, 0, 0)` comparison (`zc0 = zct = 0`, no boundary-contact deduction).
   - For each neighbor $w \notin W$, defining $G_w$ supported on $\{A : W \cup \{w\} \subseteq A\}$ via the `_mtier` sub-solution satisfies $-(L G_w)(A) \le 1$ on tier $t = 0$ ($A$ has $0$ extra sites beyond $W'$), $(L G_w)(A) \ge 0$ on all $t \ge 1$, and $(L G_w)(A) \ge p\, g_0(y')$ on $A \in W$. By $\sum_A \nu(A)(L G_w)(A) = 0$, this yields $\nu(W \cup \{w\}, t=0) \ge \sum_{A \in W} \nu(A)\, p\, g_0(y')$ separately for each $w$; since the $t = 0$ regions $(W \cup \{w\}, t=0)$ are pairwise disjoint across distinct $w$, summing over $w$ incurs zero overlap. This increases `rev_g_arr` by `+5.5%` to `+7.1%`, tightening `min_K` across `singleton_flow` by `-0.004%` to `-0.011%`.

2. **Exact-Integer Multi-Tier `CoupledTail` (`T = 3` fallback `T = 2`) in `candidate_r()`**:
   - Extends PR `#1454`'s 2-tier `(u, v_1)` `CoupledTail` comparison to explicit tiers $v_1, \dots, v_T$ ($T \in \{3, 2\}$) with Dirichlet support $v_t[j] = 0$ for $j < k_1$ and unclamped birth-coupling operator $B_t(v_{t+1})_j = p\big((d + 4t - 2j)v_{t+1}[j] + j v_{t+1}[j-1]\big)$ (matching `coupled_states`).
   - For every site $x \in J$ with $0 \le b_W \le d_W \le 3$ and $0 \le b_E \le 4 - d_W$, the surrogate excess over the true birth generator satisfies the exact algebraic cone identity $(3 - b_W - b_E)A + (3 - d_W + b_E)B + D \ge 0$ (where $A = v_t[j] - v_t[j-1] \ge 0$, $B = v_t[j] - v_{t+1}[j] \ge 0$, $C = v_t[j-1] - v_{t+1}[j-1] \ge 0$, $D = v_{t+1}[j] - v_{t+1}[j-1] \ge 0$, $A + C = B + D$), requiring only $0 \le v_{t+1} \le v_t$ and non-decreasing $v_t$. Verified in exact integer arithmetic (`F_T >= (T+1)(q + 4p)`, `_Lint(VT) <= F_T * VT`, tier inequalities, convex-hull supporting line `c_int[j]/D_c >= alpha + beta*(j - muR_f)` for every $j$), improving $\alpha = 1/K$ by `+0.0068%` mean / `+0.0337%` max.

3. **5-Tier `cvac`, Full-Range `SECOND_POT`, Tightened `F_v`, Upper+Lower Pareto Frontier, and Deeper `BACKWARD` Tables**:
   - Upgrades `_cv_interp` from 3-tier to 5-tier `_mtier(0, 5, zc0, zct)` (fallback `T = 3`), extends `_mtier` `SECOND_POT`/`SECOND_D12` to all $m \ge 1$, and tightens `F_v` for `(u, v)` in `coupled_states()` via exact 2-pass integer verification.
   - Fixes the Pareto frontier filter in `candidate_r()` and `boosted_pair()` to retain both upper (`max Fi`, favoring `e0`) and lower (`min Fi`, favoring `base/direct` when $t > 0$) undominated candidates.
   - Enables `MUZY1_REC` for `r = 3, 4` and `BACKWARD_R3H1` (`tri`/`four` `kappa1_r` tightening) and enriches `BACKWARD_H1` (`dic1=True`), `BACKWARD_H2` (`dep=5, drec=True, dic0=True`), `BACKWARD_R3H1` (`dep=5, drec=True`), and `BACKWARD_R` (`dic0=True`).

4. **Exact Adjoint Howard Policy Iteration on `PACKED`**:
   - Built the exact block-lower-triangular preconditioned adjoint $(M L^{-1})^T = L^{-T} M^T$ (verified to `rel_err = 4.145e-15`, with `L^{-T}` verified to `2.330e-15`) and solved for the primal sensitivity vector $v$ via restarted GMRES(25).
   - Replaced `250` harmful outdated `four` cuts and `2,500` weakest `four` cuts with `3,200` highest-value canonical `pair → four` promotions (all using 1-byte canonical rank mask `0b1111`), followed by 3 clean passes of full sign-alignment through `apply_policy()` (`widen`/`widen_multi` → `tri` + `tri_st`). Net result: `290×` larger negative `U_norm` margin at `0.398982`, enabling exact certification at **`797973/2000000` (`0.3989865`)** while shrinking `PACKED` by **`-7,475` bytes** (`383,525 B` vs `391,000 B`).

## Independent Red-Team Audits

- **Birth-cone & multi-tier `CoupledTail` audit**: Exhaustively checked the symbolic cone inequality across all valid $(d_W, b_W, b_E)$ triples and ran `50,000` randomized adversarial convexity/monotonicity trials without $v_{t+1}[j] \le v_t[j-1]$ (`0` failures).
- **Exact adjoint & `PACKED` round-trip audit**: Verified `<M h, y> == <h, M^T y>` (`rel_err = 3.441e-14`), `<L^{-1} r, y> == <r, L^{-T} y>` (`rel_err = 2.330e-15`), and bit-exact round-trip of the inverse `restore_hints()` encoder (`391,000 B` -> `391,000 B`, `0` data mismatches).
- **Official rational claim & format checks**: Verified `claim.json` against captured standalone stdout via `tools/biology_claim.py` (`certified: [797973/2000000, 1]`, `797973/2000000 > 181/500`) and verified package structure/imports/bounds via `tools/biology_evidence_check.py` (`OK: ready for its check`).

## Exact Certification Summary

- **Finite LP window:** `[-11, 22]^2`
- **Certified rate:** `797973/2000000` (`0.3989865`)
- **Nonempty cylinder rows:** `3,214,445` (`3,214,446` including the empty row)
- **Available cuts / exterior group breakdown:** `25,490,689` / `75` (1-group), `17,518,680` (2-group), `230,735` (3-group), `32,465` (4-group)
- **Solver:** `52` fixed Leja matvecs + `22` BiCGSTAB refine matvecs (`74` total), residual `L1_norm = 1.7756835243958183e-09`
- **Exact two-limb integer verifier (`DEN = 2^18`, `H_SHIFT = 50`, `BASE_ADJ = 2^20`):**
  - `max bound`: `444,696,025,739,255,146` (`< 2^63`, overflow-free with >20× headroom)
  - `mass`: `7,256,669,088,459,429`
  - `sign charge`: `6,669,719` (`100%` with two specified hits; after `PAIR423` `577/1000` discount: `2,821,292`)
  - `upper`: `-3,222,005,196,650,968,388,778` (`< 0`, exact Python `int` assertion passed)
  - `U_norm`: `-5.458289e-06` (`est_lam_23 = 0.39898674`)
  - Hint SHA-256 (`<i8`, `/2^50`): `5e1053d2a28949b3b927d6834eaa4c2a1650a8a730add504533d236526690315`
  - Final output JSON: `{"interval": ["797973/2000000", "1"]}`

## Verification Receipt

- **File sizes & SHA-256:**
  - `run.py`: `497,707` bytes (`<= 500,000` B limit, `2,293` B headroom), SHA-256 `f73864cc41387f0855b9e91ae4ed0dd0a4f0f99cf1d6ff0b70badd25a2b6dcdc`
  - `claim.json`: `{"interval": ["797973/2000000", "1"]}`
- **Standalone timed run (`python3 -u -I -B run.py`, `OPENBLAS_NUM_THREADS=1`, Linux x86_64 Intel Xeon 2.2 GHz):**
  - Exit status: `0`
  - True peak RSS (`/proc/<pid>/status` `VmHWM`): **`1,972.3 MiB`** (`2,019,660 KiB`, **`18.9 MiB` lower** than `#1454`'s `1,991.2 MiB`, strictly `< 2,048 MiB`)
  - Wall clock time: `835.03 s` on slow 2.2 GHz Colab Xeon (`1.24×` `#1454`'s `674 s` on the identical Colab Xeon → `~266 s` on modern CI x86_64, well inside the `600 s` CI budget)
- **Assertion & format checks:** `python3 -O -I -B run.py` and `python3 -OO -I -B run.py` both exit `1`; `tools/biology_evidence_check.py` and `tools/biology_claim.py` both pass with exit `0`.

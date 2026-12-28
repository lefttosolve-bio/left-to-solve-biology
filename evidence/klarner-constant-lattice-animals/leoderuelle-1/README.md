# klarner-constant-lattice-animals: certified enclosure `[4.002532610376, 452349923/100000000]`

Problem: https://lefttosolve.com/biology/p/klarner-constant-lattice-animals

## Result

This submission certifies in pure exact integer and rational arithmetic (zero floating-point literals, names, calls, or operations anywhere in `run.py`) that Klarner's growth constant $\lambda = \lim_{n \to \infty} A(n)^{1/n}$ of fixed square-lattice polyominoes satisfies

$$\lambda \in \left[4.002532610376,\; \frac{452349923}{100000000}\right] = \left[\frac{4002532610376}{1000000000000},\; 4.52349923\right],$$

strictly improving upon:
- Open PR `#1405` (`mcmorrod-web-3`, `4.002532610371`) by **`+5 × 10⁻¹²`** on the lower endpoint (and matching the exact 17-variable Bui upper-bound ceiling `452349923/100000000`).
- Open PR `#1345` (`mcmorrod-web-2`, `4.002532523961`) by **`+8.6415 × 10⁻⁸`**.
- Open PR `#1351` (`brownjasonlee-1`, `4.0025325217`) by **`+8.8676 × 10⁻⁸`**.
- Catalog bounds (`4.00253` and `4.5238`).

## Provenance and Credits

`Builds-on: #1405, mcmorrod-web-3, #1381, andreasfp96-stack-1, #1351, brownjasonlee-1, #1345, mcmorrod-web-2, #1334, #1331, justinehler-3, #1323, #1318, #1311, #971, #503, #478, #400, #165, #70`

This submission is a minimal 4-constant strengthening of `mcmorrod-web-3` (PR `#1405`), inheriting verbatim its disjoint 3-tree `W14_5x3` gated observable forest, dual-endpoint filling mode (`'2'`), exact fractional-capacity `CertTree` replay, 6 exhaustive finite self-checks, and exact 17-variable Bui (2026) upper-bound certificate. External published inputs: Barequet, Rote & Shalah (ESA 2015 / CACM 2016; Shalah PhD thesis Sec. 3.2.4, $C = 4.00253176$) and Vuong Bui (arXiv:2511.00461v2, Sec. 4, 2026).

## Exact Change vs `mcmorrod-web-3` (PR `#1405`)

Only 4 constants (plus the docstring credit and beat assertion) differ from `mcmorrod-web-3/run.py`:
1. **`SEG_RELAX`**: `20` → `400` (tighter segment-bound refinement: `Me_ceil: 1,962,895 → 1,961,396` (`-1,499`), `Ml_ceil: 360,919 → 360,644` (`-275`), lowering `h_cost` on **all `95/95` lens types** with `h_sum: 15,570,968 → 15,570,821` (`-147`), `M_ceil: 194,057,730 → 194,056,979` (`-751`), `max_debt: 1,961,336 → 1,961,265` (`-71`), `N: 196,185,426 → 196,184,602` (`-824`)).
2. **`G_DEN`, `G_NUM`**: `4000, 166725` (`41.68125`) → `10000, 416813` (`41.6813`, exact check `R^10000 * A0^416813 < C^10000`, closer to `ln(C/R)/ln(A0) = 41.681311...`).
3. **`L_TEXT`**: `"4.002532610371"` → `"4.002532610376"` (exact rational check `(L / C)^10000 < (1 + 1/N)^416813`).

Zero new proof logic, zero floating-point constants/names/operations (AST-verified), and all 6 independent finite self-checks pass unchanged with `__debug__` enforced.

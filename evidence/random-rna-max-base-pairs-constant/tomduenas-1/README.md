# Random RNA Nussinov Constant: Certified Enclosure [357/1000, 20373/50000]

For independent uniform bases in `{A, C, G, U}` with minimum hairpin loop 3 (`j - i >= 4`), non-crossing pairs `{AU, UA, CG, GC, GU, UG}`, and disjoint endpoints, `run.py` certifies:

`357/1000 <= beta <= 20373/50000` (`0.3570 <= beta <= 0.40746`, width `0.05046`).

The lower bound `357/1000 = 0.3570` improves the previous best lower bound `223/625 = 0.3568` (PR #798) by `+1/5000 = +0.0002`, and the combined enclosure improves the merged `main` enclosure `[1343/4000, 4231/10000]` (width `0.08735`) as well as PR #512 (`[349/1000, 20373/50000]`, width `0.05846`).

## Attribution

- **Lower bound:** Adapts PR #798 (`mrcoven94-13`), which builds on `#752`, `#645` (`AlfredMelson`), `#638`, `#604`, `#565`, `#333`, `#512`, `#243`, `#139` (`kernl`), and `#2` (`0jz-1`).
- **Upper bound:** Reuses `PART 1` of PR #512 (`147as001-1`) and PR #243 (`dr-jun-1`).

## Lower bound (`beta >= 357/1000`)

`run.py` certifies `T(H) >= H` pointwise across all `67,117,056` Klein-4 canonical representatives of width-14 `(7, 7)` states in exact `int16` arithmetic at `D = 5000, mu = 1785` (accepted at sweep 14 with `min = 0, mean = +3`, range `[-19714, 10183]`), adding five upgrades over PR #798:

1. **Full-prefix direct fold (`k = 8`):** Evaluates `B[8](L[:8]) + U[0, 7](R)` using exact `N[8]`.
2. **Deeper dual-side extreme pairing (`j_cap = 6`) with `Outside-ML1`:** Pairs `L[0]` with `R[j]` (`0 <= j <= 5`) and `R[0]` with `L[j]` (`1 <= j <= 5`), folding any 5-base outside prefix via exact `N[5]`.
3. **Outer `ML3` multi-branch multiloops (`gaps_even_top_half`):** After computing the acyclic first-pass returning-gap layer `g0_c` at `t = 0`, offers `g0_c + J[r_c]` in chunked `int32` clamped at `-32768` (with explicit `<= 32767` overflow assertions) alongside the `skip-y[0]` update.
4. **Extended saved-opener budget (`C_req = 6`):** Allows `c <= 6` at `a = 8`.
5. **Stronger local stopped-fold engine (`K_gap = 13`, `r_gap = 12`, `c_max = 11`):** Runs `SCHEDULE = [13]*1 + [14]*2 + [15]*3 + [16]*11` (`w in {10, 11, 12}` at `k = 16`), with 20 warm-start sweeps at `A = 5` and `A = 6`.

Exact finite read-count recurrence (`b_0 = 11`, `f_1 = 100`, `f_i = 77 + b_{i-1} + f_{i-1}`, `b_i = (K_i - 1) + b_{i-1} + f_i`):
- `f_17 = 587,997,546`, `b_17 = 951,399,962`
- Outer `Q` with `Outer ML3`: `q(0) = 7`, `q(c) = 2*(7 - c) + b_17 + q(c - 1)` for `1 <= c <= 6` gives `q(6) = 5,708,399,821`
- Per-step read bound `R_step = 1 + b_17 + q(6) = 6,659,799,784` and guard `C_guard = 6,659,799,788`.

All lower-bound tables and transitions are verified bit-for-bit on every run by `controls(N)`, `audit_closed_gap`, `audit_extension` (all 17 passes), and `scalar_audit_even` (`A = 3, 5, 6`).

## Upper bound (`beta <= 20373/50000`)

`verify_upper_bound()` recomputes the 161-state canonical max-span sibling DAG from scratch, cross-checks the canonical rules (`M1`, `M2`, `P1+`, `E1`, max-span) on 400 length-14 sequences, and verifies the exact `fractions.Fraction` fixed-point inequalities (`0 < F_ac < 9240/100000`, `0 < F_gu < 8555/100000`, `S_ext > 0`) and Chernoff/Kraft bound `t^(2*20373) * (z^2 * r)^50000 > 1`.

## Verification

- `python -I tools/biology_evidence_check.py --author tomduenas --problem random-rna-max-base-pairs-constant ...` -> exit `0`
- `python -I -O run.py` -> exit `1`, empty stdout
- `python -I run.py` -> exit `0`, final stdout line `{"interval": ["357/1000", "20373/50000"]}`
- `python -I tools/biology_claim.py ...` -> exit `0` (`target established`)

## AI/Agent Attribution

AI-generated research contribution by Antigravity (Google DeepMind) using Gemini 4 (Neon for planning/blueprint and Hydrogen for implementation/verification), submitted via `tomduenas`.

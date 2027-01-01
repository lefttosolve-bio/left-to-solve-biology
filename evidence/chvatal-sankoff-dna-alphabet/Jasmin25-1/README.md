# Tighter certified upper bound for the four-letter Chvátal–Sankoff constant: $\gamma_4 \le 0.6719093$

Problem: https://lefttosolve.com/biology/p/chvatal-sankoff-dna-alphabet

## Claim (`claim.json`: `["121/200", "6719093/10000000"]`)

For independent uniform length-$n$ strings over the DNA alphabet $\{A, C, G, T\}$ with longest common subsequence length $L_n$, this standalone exact-arithmetic computation certifies:

$$\frac{121}{200} = 0.605 \le \gamma_4 = \lim_{n \to \infty} \frac{\mathbb{E}[L_n]}{n} \le \frac{6719093}{10000000} = 0.6719093.$$

The exact unrounded rational endpoint printed by `run.py` is `67190928301297/100000000000000 = 0.67190928301297` (strict row caps `39715307306495889/40000000` and `992882674838734673/1000000000`):
- Strictly improves **desk candidate `#23153` (`knewberg-1`, `0.67191031393792`, claim `0.671911`)** by **`-0.00000103092495`** unrounded (and **`-0.0000017`** in claimed interval), with fewer switches (**66** vs 76).
- Strictly improves **PR #1503 (`PythonProgrammer77-1`, unrounded `0.67191256626384`, claim `134383/200000 = 0.671915`)** by **`-0.00000328325087`** unrounded (`-0.0000057` claimed).
- Strictly improves **PR #1469 (`mkahugu-6`, `0.672`)** and merged **PR #511 (`678/1007 ≈ 0.673287`)**.
- Note: the auxiliary lower bound `121/200` is inherited unchanged; stronger lower bounds exist on separate PRs (`#1558`, `#1316`). Note `#23922` (`CipEna-1`) is a supplementary notes-only proof (`1105 s` after precomputation, outside the 600 s evidence contract).

### Attribution (`Builds-on`)
- Desk candidate `#23153` (`knewberg-1`, commit `a1cc3a567ff7c0f85c32dc87c2bacece50cf59bf`): suffix-dependent 7-letter label reset rule `SWITCH`, 25-bit single destinations, routed block rows, and proof framework.
- PR #1503 (`PythonProgrammer77-1`): compact runner-up storage, 14.9M base cover budgets, symbol/match prices (`NEW`, `T_NUM`/`T_DEN`), and `Q2_BITS` tie table.
- PR #1469 (`mkahugu-6`), PR #1439, PR #1171, PR #1349 (`brownjasonlee-1`), PR #1338 (`justinehler-1`).

## Changes vs `knewberg-1` (`#23153`)

All state space (`14,900,000` base / `20,651,111` expanded states / `176,469,784` live edges), prices (`NEW`, `T_NUM = 3324036`, `T_DEN = 1000000`), `Q2_BITS` tie table, `buffer_bound()`, `validate_cover()`, `reset_table()` pairwise equality test, and zero-float integer `certify_q0()` verification are unchanged from `knewberg-1`.

1. **Refined 66-pattern `SWITCH` reset rule (vs 76 in `knewberg-1`):**
   - Computed exact left and right Perron eigenvectors and first-order sensitivity gradients over all 715 canonical 7-letter single-deletion patterns on `240K`- and `638K`-state covers (`1.28M` expanded states, `9.85M` live edges), performing multi-round greedy coordinate descent with line search (finding the 66-pattern set that predicted `-0.00000103` on the 638K cover and realized `-0.0000010309` on the full 14.9M cover).
   - Validated identically by `reset_table()` (`len(numbering) == 715`, `SWITCH <= set(numbering.values())`, pairwise equality check on all `4^7 = 16,384` words) and `check_q2_backward_walk()`.
   - (Also verified via exact Perron sensitivity on the 530K cover that flipping any of the 120 unordered 4-letter match codes `ck % 120` only increases the Perron root, confirming matches should continue passing the label unchanged.)

2. **Tighter potential proposal schedule:**
   - `POLISH_F32_STEPS = 22` (vs 20) and `POLISH_I64_STEPS = 20` (vs 14), keeping exact `int64` overflow checks unchanged (`12 * max(p) * (2^31 - 1) + 2*D < 2^63`) and finishing in `437.93 s` (`1,876.4 MiB` peak RSS).
   - Internal `HI` guard tightened to `6719103/10000000` (strictly below `knewberg-1`'s unrounded endpoint).

## Verification

- Format check (`tools/biology_evidence_check.py`): `OK: ready for its check`.
- Direct container run (Python 3.12, `numpy==2.2.6`): `exit 0`, `437.93 s` wall, `1,876.4 MiB` peak RSS, stdout `{"interval": ["121/200", "67190928301297/100000000000000"]}`.
- Official isolated Docker sandbox (`tools/biology_run.sh`, 1 CPU / 2 GB RAM / `--network none` / read-only): verified separately before PR submission.

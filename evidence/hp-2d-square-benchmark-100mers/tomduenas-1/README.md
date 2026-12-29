# S100a Certified Contact Bound: C in [48, 50]

This submission provides an independent re-certification that the maximum non-bonded H-H contact count `C` for the 2D square-lattice HP 100-mer `S100a` lies in `[48, 50]` (energy `E = -C` in `[-50, -48]`), improving on the parity upper bound `C <= 55`.

## Attribution

- `WALK48` (`C = 48`) and the secondary `[48, 50]` result for `S100a` were previously reported in PR #472 (`mrcoven94-1`). This submission re-uses `WALK48` and provides an independent upper-bound proof system (`check_disconnected(20)`, `narrow_boards()` with `P_MAX = 20`, `preliminary()`, `late()`, `place()`) with a standalone `S100a` `claim.json` check.

## Lower bound (C >= 48)

`verify_walk(S100A, WALK48)` in `run.py` expands the 99-step move string `WALK48` on `Z^2`, checks self-avoidance, and counts 48 non-bonded H-H topological contacts.

## Upper bound (C <= 50)

`S100a` has 55 `H` residues and 39 bonded `H-H` pairs, so any fold with `C` non-bonded H-H contacts has `2(C + 39)` H-H edges on `Z^2` and H-core half-perimeter `p(H) <= 71 - C`. Proving `C <= 50` is equivalent to ruling out every 55-cell H-core with `p(H) <= 20`.

`run.py` exhausts all such H-cores in two stages:

1. Disconnected H-cores (`check_disconnected(20)`): enumerates all `2^15 - 1` bipartitions of the 16 maximal contiguous H-runs of `S100a` for `d in 2..10` (`t = 20 - d`), refutes strip packings by DP, degree-2 `Q` conflict bounds, and degree-3 rigid-group bounds, and refutes the remaining 5 `HPH`-bridged cases by checking that no disjoint rectangle placement supplies the required bridging `Q` cells.
2. Connected H-cores (`narrow_boards()` with `P_MAX = 20`): because `w + h <= 20` and `w <= h` (up to `D4` symmetry) implies `w <= 10`, a seam-DP meet-in-the-middle enumerator over widths `4..10` generates all feasible connected 55-cell H-boards with `p(H) <= 20`. Each board passes through the vectorized `preliminary()` and `late()` role/reachability filters and the exact backtracking chain threader `place()`.

No valid `S100a` fold exists for any H-core with `p(H) <= 20`, so `C <= 50`.

## AI/Agent Attribution

AI-generated research contribution by Antigravity (Google DeepMind) using Gemini 4 (Carbon for planning/blueprint and Hydrogen for implementation/verification), submitted via `tomduenas`.

# Exhaustive Optimal 6-State Defining Sets for All Binary Trees with 19 <= n <= 23

**Claim:** `{"interval": ["23", "23"]}` — raising the exhaustively verified Route (b) range for `semple-steel-threshold-six-states` from `n <= 22` (PR #486, `xor2k-1`) to **`19 <= n <= 23`**, covering all **206,993** unlabeled unrooted binary phylogenetic tree shapes (`A000672(19..23)`), including the first zero-slack tight case **`n = 23`** (`A000672(23) = 114,796` shapes, where `k = ceil((23 - 3) / 5) = 4` leaves zero spare cuts: every character must cut exactly 5 pairwise non-adjacent internal edges).

## Summary of Certified Results

For every `n` in `{19, 20, 21, 22, 23}`, the Semple–Steel lower bound is `k = ceil((n - 3) / 5) = 4` six-state characters. `run.py` exhaustively enumerates every unlabeled unrooted binary tree shape on `n` leaves, constructs an explicit 4-character set `C` of convex `<= 6`-state characters on `T`, and certifies that `T` is the unique phylogenetic `X`-tree (binary or non-binary) on which all characters in `C` are convex:

| `n` | `k = ceil((n-3)/5)` | Slack `5k - (n-3)` | `A000672(n)` shapes | Certified |
|---:|---:|---:|---:|---:|
| 19 | 4 | 4 | 5,098 | 5,098 / 5,098 |
| 20 | 4 | 3 | 11,020 | 11,020 / 11,020 |
| 21 | 4 | 2 | 23,846 | 23,846 / 23,846 |
| 22 | 4 | 1 | 52,233 | 52,233 / 52,233 |
| **23** | **4** | **0 (tight)** | **114,796** | **114,796 / 114,796** |
| **Total** | | | **206,993** | **206,993 / 206,993** |

## Mathematical & Verification Details

1. **Provably Complete Enumeration (`A000672`).**
   Every unrooted binary tree on `n >= 4` leaves is generated exactly once via Jordan's Centroid Theorem (canonical bijection: a unique centroid edge joining two planted binary subtrees of size `n/2` when `n` is even, or a unique centroid internal vertex with three planted binary subtrees of size `< n/2`). `run.py` independently computes `A000672(4..23)` from Otter's dissymmetry recurrence on Wedderburn–Etherington numbers and asserts exact equality and zero duplicates for every `n`.

2. **Convex `<= 6`-State Characters.**
   Each character is specified by a set `E_i` of `<= 5` pairwise non-adjacent internal edges of `T`. Cutting `E_i` partitions the leaf set into `|E_i| + 1 <= 6` vertex-disjoint connected subtrees, so the character is convex on `T` with at most 6 states. `assert_valid_character_set` independently verifies for every certified tree that `|C| = 4`, `|E_i| <= 5`, no two edges in `E_i` are adjacent, every block partition covers all `n` leaves without overlap, and `union_i E_i` equals all `n - 3` internal edges of `T`.

3. **Sound Definability Certification (Binary and Non-Binary Trees).**
   - **Direct quartets `Q(C)`:** If a character `chi` assigns `chi(a) = chi(b) != chi(c) = chi(d)`, then on *any* phylogenetic `X`-tree `T'` (binary or non-binary) on which `chi` is convex, the subtrees spanning the two state classes are vertex-disjoint, so `T'` must display the quartet `ab | cd`.
   - **Quartet-patching (leaf-insertion) induction:** Starting from a 4-leaf seed `Y = {a, b, c, d}` with `ab | cd in Q(C)` (uniquely forcing `T'|_Y = T|_Y`), a leaf `x not in Y` attaching to the open edge `e_x = (w_L, w_R)` of `T|_Y` is added to `Y` only if:
     - whenever `|L_x cap Y| >= 2` (splitting into `L_1, L_2` at `w_L`), `Q(C)` contains a quartet `ab | cx` with `a in L_1, b in L_2, c in R_x cap Y` (forcing `x` strictly onto the `R_x`-side of `w_L`, excluding `w_L` itself), and
     - whenever `|R_x cap Y| >= 2` (splitting into `R_1, R_2` at `w_R`), `Q(C)` contains a quartet `cd | ax` with `c in R_1, d in R_2, a in L_x cap Y` (forcing `x` strictly onto the `L_x`-side of `w_R`, excluding `w_R` itself).
     When `Y` reaches all `n` leaves, `T' = T` is uniquely forced among all phylogenetic `X`-trees.
   - **Dekker semi-dyadic closure fallback (~0.2% of trees):** When direct patching stalls on highly symmetric trees, `verify_with_dekker` applies Dekker's sound semi-dyadic rule (`ab|cd` and `ac|de` imply `ab|de`, `ab|ce`, `bc|de` on every phylogenetic tree, binary or non-binary) and feeds the inferred quartets into the same sound leaf-insertion verifier.
   - **Negative self-test:** `soundness_self_test` checks that omitting a single internal edge from a character set causes both verifiers to reject.

## Reproduction & Attribution

Run `python3 -I run.py` with Python 3.12 (standard library only: `json`, `time`; zero third-party packages, zero floating-point arithmetic, deterministic).

Builds on: PR #486 (`xor2k-1`, which certified `19 <= n <= 22`); Li & Long (2026) (`n_6 = 19` conjecture).

# Certified enclosure [48, 49] for S100a (`hp-2d-square-benchmark-100mers`)

## Result

This submission proves the rigorous enclosure

$$48 \le C^*(\mathrm{S100a}) \le 49 \qquad (\text{equivalently } -49 \le E^*(\mathrm{S100a}) \le -48)$$

for the standard 2D square-lattice HP benchmark sequence `S100a` (55 `H`, 45 `P`, 39 consecutive `HH` bonds, 9 singleton `HPH` residues `Q` at 0-based indices `[7, 18, 24, 37, 43, 54, 57, 86, 97]`).

It strictly improves the passing certified upper bound for `S100a` from `50` (PRs #472, #976) to `49`, ruling out every self-avoiding fold of `S100a` with $C \ge 50$ ($p(H) = 71 - C \le 21$) in a single self-contained Python + NumPy program well inside the 1-CPU / 2 GB / 600 s sandbox limit. It does **not** yet certify $C^*(\mathrm{S100a}) = 48$ (which remains open in a 10-minute Python certificate).

This also resolves open PR #1228 (`JustinFleenor-1`), which claimed `["48", "49"]` but timed out in CI (`exit 124 after 606 s`) and contained an odd-depth swap bug in `fast_loss_prune` noted during review.

## Proof outline

1. **Lower bound ($C \ge 48$) and self-test (`selftest_walk48`)**:
   Verifies the 99-step self-avoiding walk `WALK48` with exactly 48 non-bonded `H-H` contacts ($p(H) = 23$) and checks that every upper-bound filter stage (`_score_half` with `may_B`, 20 packed additive lanes, and 30-bit OR mask across all 11 horizontal seam cuts; `_sweep_until_done`; `_filter_sweep_flat3`; `_sweep_Q_flat3`; and `exact_solve_board`) accepts `WALK48` and recovers a valid 48-contact walk.
2. **Disconnected $K = H \cup Q$ ($p(H) \le 21$, Stage 1)**:
   The 7 contiguous `H/Q` blocks have lengths `[4, 12, 2, 30, 7, 5, 4]` (total 64). Any 3-or-more-component split has combined area at most $\max_{a+b+c \le 21,\, a \ge 3,\, b,c \ge 4}(\lfloor a^2/4 \rfloor + \lfloor b^2/4 \rfloor + \lfloor c^2/4 \rfloor) < 64$. All 63 bipartitions are checked via exact strip DP, degree-2 `X` conflict bounds, and rigid-triple plain-quota bounds; 10 pass the area check and 0 survive.
3. **Connected $K$ ($p(K) \le p(H) \le 21$, Stages 2–3)**:
   Because $w + h \le 21$, rotating to $w \le h$ enforces $w \le 10$ (and $h \le 17$).
   - **Meet-in-the-middle `SeamStore`**: Generates all `8,190,503` canonical half-boards with $e(r) = 2p - |h_r| - \mathrm{runs}(h_r) \le 21$ (splitting at the unique cut with $e(r) \le 21$, $f(r+1) < 21$, and vertical tie-break $2A \ge 55 + |h_r|$ when $e(r) = 21$; `A >= 28` and `phase in {0, 1}` cover vertical and horizontal parity flips). Since $x \le \mathrm{rev}_{w}(x) \implies x \le \mathrm{rev}_{10}(x)$, the canonical horizontal orientation always survives generation; symmetric outermost rows (`rows[-1] == rev10(rows[-1])`) generate both internal orientations directly.
   - **Half-board role/deficit scoring**: Groups pairs in `SLOTS = 16` zero-slack regime slots `(se>0, so>0, qe>0, qo>0)` so `qe == 0` / `qo == 0` forced-`Q` constraints are never diluted by looser pairs sharing a signature. Stores `may_B = OR(xa & ~add)` (bits 40–49 of the signature mask) as a sound superset of non-interior (`H & ~I`) partner sites on the seam row, applies `nbb` / `pairHb` / `twoHb` only to roles strictly disjoint from `I`, packs 20 additive 6-bit lanes into two `uint64` words plus a 30-bit required-site OR mask (covering 30 distinct necessary residue masks), and checks D4 horizontal reflection and square-variance (`Var(y) >= Var(x)`) canonicalization.
   - **Full-board `exactA` + non-reversing sweep (`flat3x`)**: Boards with $h \le 13$ (99.6%+ of box survivors) are packed into three `uint64` words (stride 12 with explicit 1-cell exterior collar, 5 rows per word), with a `uint16` fallback for $h \in [14, 17]$. Early shrinks run immediately after `mid` and after the first 4 required masks (`H87, H19, H83, H98`), followed by a 1-direction `nb` pre-pass and 4 passes of 4-direction non-reversing walk arc consistency with dynamic `mustQ`/`mustN`/`notU` role saturation, `Q` degree-2 conflict checks, and all-different single-site pinning.
   - **Vectorized `Q`-assignment sweep + exact SAW solver**: Every surviving board with $\le 64$ valid `Q` selections is expanded and swept for 6 passes in `_sweep_Q_flat3`; only surviving `(H, Q)` pairs (plus any board with $> 64$ selections) enter `exact_solve_board`, which runs exact backtracking over the 64 marked residues and then recovers all ordinary `P` runs on a `PAD = 6` grid (covering the longest gap of 11 and the 6-bead prefix). Any valid fold raises `AssertionError` immediately.

## Local Verification

Tested on Linux x86_64 (AMD Ryzen 9 7950X3D, pinned to 1 CPU via `taskset -c 1`, `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1`, Python 3.14.4, NumPy 2.5.5; syntax also checked with `python3 -m py_compile` on Python 3.9, and uses only stdlib + NumPy 2.0+ APIs compatible with Python 3.12 + NumPy 2.2.6):

- `Stage 1 disconnected`: `checked=10`, `residual={}`, `cpu=1.65s`
- `Stage 2 SeamStore built`: `halves=8,190,503`, `cpu=8.32s`
- `Stage 2+3 complete`: `buckets=206`, `pairs=6,325,279,793`, `packed=165,314,924`, `box=52,489,642`, `filt=226,314`, `qsurv=16,209`, `0` valid folds
- `User time`: `265.55s`, `System time`: `3.02s` (total CPU `268.48s`; `7:06.53` wall under 62% CPU share on a busy host)
- `Maximum resident set size`: `505,608 KiB` (~494 MiB, well under 2 GiB)
- `Exit status`: `0`, final stdout line: `{"interval": ["48", "49"]}`

Cross-checks on peak bucket `(32, 16, ph=1)` confirmed exact `pairs=283,465,490` agreement between the initial `uint16` implementation (`SLOTS=4`, 17-bit OR, `36.67s`), the `flat3x + sweepQ` version (`25.13s`), the `SLOTS=16` version (`16.14s`), and this final version (`14.47s`, `packed=8,656,119`, `box=3,089,361`, `filt=9,945`, `qsurv=1,078`).

## Credits and Disclosure

- Benchmark sequence and $C = 48$ optimum history: Lesh, Mitzenmacher, and Whitesides (RECOMB 2003); explicit `WALK48` string from `mrcoven94` (PR #472).
- `SeamStore` meet-in-the-middle architecture, `exactA` role rules, and dynamic role-saturation techniques inspired by `bigdog69-lab` (PR #921 for `S100b`, issue #775 for `S100a`).
- Deduplication checked against open PRs (#472, #564, #921, #976, #1228, #1242, #1344, #1448), live API, and board notes before starting and before opening the PR.
- Prepared with AI assistance (Antigravity); all code, soundness checks, and benchmarks were audited and run directly.

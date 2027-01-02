# Rigorous 395-decimal-place enclosure of the 1952 Hodgkin–Huxley fold of periodic orbits

Problem: https://lefttosolve.com/biology/p/hodgkin-huxley-fold-of-cycles

## Claim (`claim.json`)

The saddle-node bifurcation of periodic orbits (fold of cycles) current $J_{\mathrm{LPC}}$ of the standard 1952 Hodgkin–Huxley neuron model is rigorously enclosed to width **`10^{-395} μA/cm²`** (endpoint strings length `397 <= 400`):

$$
6.2603212745\ldots 1909959785664 \le J_{\mathrm{LPC}} \le 6.2603212745\ldots 1909959785665.
$$

- **+45 decimal places (`10^{45}×` tighter)** than prior commit `bd9a89d` (`10^{-350}`).
- **+110 decimal places (`10^{110}×` tighter)** than commit `bec810a` (`10^{-285}`).
- **+176 decimal places (`10^{176}×` tighter)** than PR `#1170` (`10^{-219}`).
- Strictly nested inside `bd9a89d`'s verified `10^{-350}` interval.

## Method & Verification Upgrades

- Polished `SEEDS` to 415 center digits (`T_0` accurate to `~250+` digits via `±10^{-130}` central difference, `lin1[3] = -2.29e-218`, `dT_fix = +2.40e-217`, `quad1[3] = 0.0476642809902756593`).
- Scaled fixed-point precision to `BITS_CENTER = 1460` (`DIGITS_CENTER = 415`), `BITS_SIDE = 1235` (`DIGITS_SIDE = 352`), `HSTEP = 10^{130}` (`GUARD_MAX = 650`, `iv.dps = 450`, `mp.dps = 440`), tightening closure/slope/curvature guards to `10^{-333}`, `10^{-250}`, and `10^{-265}`.
- Applied two bit-exact integer optimizations in `step()`:
  1. Replaced `x // (m * 2^b)` with exact `(x >> b) // m` (identical in Python floor division for all `x in Z`, `m >= 1`, `b >= 0`).
  2. Exploited convolution symmetry in the three squarings `m^2`, `n^2`, and `n^4`.
  Both were verified bit-for-bit identical against the unmodified script over 40 steps (`1.16×` faster per step).
- `tools/biology_evidence_check.py`: `OK: ready for its check`.
- `tools/biology_claim.py`: exact rational nesting certified.
- Official isolated Docker sandbox (`lts-biology-run:ba0c7bb96b07`, Python 3.12, `--network none --cpus 1 --memory 2g --memory-swap 2g --pids-limit 128 --read-only --tmpfs /tmp:size=256m --cap-drop ALL --security-opt no-new-privileges`, `PYTHONDONTWRITEBYTECODE=1`, single-threaded BLAS): **`exit 0` in `388.92 s` (`6m29s`)**, stdout valid JSON containing `interval` (width `10^{-395}`), `T_LPC_ms` (`180` dp), `J_H1` (`360` dp), `J_H1_minus_J_LPC` (`345` dp), `d2J_dT2`, `return_map_current`, `return_map_quadratic`, and `first_Lyapunov`.

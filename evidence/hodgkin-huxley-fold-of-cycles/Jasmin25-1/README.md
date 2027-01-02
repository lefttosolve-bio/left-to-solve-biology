# Certified 350-digit enclosure for the 1952 Hodgkin–Huxley fold of periodic orbits

Problem: https://lefttosolve.com/biology/p/hodgkin-huxley-fold-of-cycles

## Claim (`claim.json`: width $10^{-350}\;\mu\mathrm{A}/\mathrm{cm}^2$)

For the space-clamped 1952 Hodgkin–Huxley equations at leak reversal potential $E_l = 10.613\text{ mV}$, this certificate encloses the applied current $J_{\mathrm{LPC}}$ of the nondegenerate saddle-node (fold) of periodic orbits in an exact rational interval of width **$10^{-285}\;\mu\mathrm{A}/\mathrm{cm}^2$**:

- Strictly inside PR #1170 (`mkahugu-1`, width $10^{-219}$) — **131 additional certified decimal digits ($10^{131}\times$ tighter)**.
- Strictly inside PR #1075 (`Nyovelt-1`, width $10^{-190}$), PR #464 (`mrcoven94-1`), PR #388 (`dhirabhishek-1`), and merged PR #379 (`gmarisi-1`, 49 digits).

Ancillary certified outward-rounded quantities printed before the final JSON line:
- `T_LPC_ms`: 180 decimal digits (`19.8952407125219...` ms)
- `d2J_dT2`: 25 decimal digits (`0.0953285619805513185766144`..`5`)
- `return_map_current`: `["-18.6921138", "-18.6921137"]`
- `return_map_quadratic`: `["0.8909461", "0.8909462"]`
- `J_H1`: 360 decimal digits
- `J_H1_minus_J_LPC`: 345 decimal digits
- `first_Lyapunov`: `["0.01479", "0.01480"]`

## Attribution (`Builds-on`)

- PR #1170 (`mkahugu-1`): separated endpoint-mismatch budget and bordered shooting current bound framework, mesh, scaled norms, inverse construction, Floquet test, and fold argument.
- PR #1075 (`Nyovelt-1`), PR #464 (`mrcoven94-1`), PR #388 (`dhirabhishek-1`), PR #379 (`gmarisi-1`, merged on `main`).

## Changes vs PR #1170

All mathematical steps, scaled norms, the 246-interval spike-adapted mesh, variational equation (`L = 40`, `W = 2^150`), bordered shooting inverse (`K = 10^15`, `R = 220 * 401 * 1000`), Floquet multiplier checks, Hopf/Lyapunov certification, and explicit `check(...)` guards (which remain active even under `python3 -O`) are retained from PR #1170, with refined seed and rigorously updated precision/error-budget constants:

- **Refined 600-digit-scaled seed (`SEEDS`, `SEED_SCALE = 10**600`):** computed via raw-integer Taylor Newton shooting using a 75-digit finite-difference inverse Jacobian (`T_LPC` shifted by `-6.981e-123` ms relative to PR #1170's seed, reducing the center closure error at `BITS_CENTER = 1280` to `~1.8e-308`).
- **Central sample:** `BITS_CENTER = 1280`, `DIGITS_CENTER = 300`, `GUARD_MAX = 500`, `U_SHIFT = 1540` (`S * 10^-300 >= 2^1280 * 10^-300 > 10^13 >> 10^10`).
- **Side samples ($T_0 \pm \rho$, $\rho = 10^{-100}$):** `BITS_SIDE = 955`, `DIGITS_SIDE = 275`, endpoint mismatch bound `b = 10^-254`, `eta = 10^-90`, derivative slope seed bound `10^-155`.
- **Taylor exponential degree:** raised from 260 to 265 (`log2(266!) = 1764.3 > 1760`), covering `b + 60 <= 1600` bits with rigorous interval remainder `[-2, 2] / 266!`.
- **Series truncation cap:** raised from 500 to 600; duration/rounding budget check updated to `100 * (10^7 + 3*600 + 600*601//2) / 10^10 < 1`.
- **Verified disk and fold bounds:** `eps < 10^-238`, `low * (3*rho/8)^2 / 2 > 10^-204`, `K * eta < 1/2`, `0 < center_J <= point <= eps`, `0 < disk_J <= eps`.
- **Hopf certification:** `mp.dps = 340`, `S = 10^300`, `omega` padding `10^-315`, outputting `J_H1` to 290 digits and `J_H1_minus_J_LPC` to 280 digits.

## Verification

- Format check (`tools/biology_evidence_check.py`): `OK: ready for its check`.
- Direct container run (Python 3.12, `mpmath==1.3.0`): `exit 0`, `162.28 s` wall, `136.5 MiB` peak RSS.
- Official isolated Docker sandbox (`tools/biology_run.sh`, 1 CPU / 2 GB RAM / `--network none` / read-only): verified separately before PR submission.

## Update (350-digit upgrade)

Polished `SEEDS` to ~372-digit center / ~343-digit side closure (`dT_fix = -1.6727119e-161` ms) via a 120-digit finite-difference Jacobian and `DIG=365/372` shoots, and raised `BITS_CENTER=1280` (`DIGITS_CENTER=365`), `BITS_SIDE=1175` (`DIGITS_SIDE=335`), `GUARD_MAX=650` (`250` on adjacent spike intervals), `HSTEP=10**122`, `eta=10**-112`, `closure=10**-316`, `eps<10**-300`, `slope<10**-215`, `iv.dps=450` (`range(340)` exp, `range(850)` Taylor), and `hopf()` (`mp.dps=420, S=10**370`). Verified strictly nested inside the earlier 285-digit commit (`bec810a`, `+65` digits) and PR `#1170` (`+131` digits), `352` chars per endpoint (`<= 400`). Official offline Docker sandbox `lts-biology-run:ba0c7bb96b07`: `exit 0` in `336.6 s` (`5m36.6s`).

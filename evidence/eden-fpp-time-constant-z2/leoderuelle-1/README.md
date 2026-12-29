# Tighter contact slack (`E_SLACK = 4`) and crossing scale for the Eden model on `Z^2`

For independent rate-one exponential passage times on the undirected nearest-neighbour edges of the square lattice $\mathbb{Z}^2$, this certified computation establishes:

$$
\frac{8033819340853}{20000000000000} = 0.40169096704265 \ \le\ \mu(e_1)\ \le\ \frac{503}{1000}.
$$

This strictly improves the lower endpoint of candidate `mocca95-1` (desk `#21554`, commit `4deb054ed704114944e0cb2700e8db3b7fef70f5`, `0.40169095996119`) by **`+0.00000000708146`** (`+708146 / 10^14`), and PR `#1361` (`Alex-Bouchet-1`, `0.40169086171631`) by **`+0.00000010532634`**. The upper endpoint `503/1000` is from Alm and Parviainen (2002), *Combin. Probab. Comput.* 11(5):433–445 (also reported in Alm and Deijfen, arXiv:1412.5924).

## What changed relative to `mocca95-1`

The modification is intentionally minimal and leaves every embedded integer table, contact/credit scale, carry/overflow bound, floating-point screening margin, and analytic lemma untouched:

1. **Contact–payment slack (`E_SLACK`)**: reduced from `12` to `4` on the existing contact grid $A = 2^{80}$ (`B_SHIFT = 19`, `K = 2^60`, `CREDIT_FACTOR = 128`). Thus the error charge per neighbouring row pair drops by a factor of $3$, from $\varepsilon = 12 / 2^{80}$ to $\varepsilon = 4 / 2^{80}$. All 257 rectangles (13 equal-leader, 240 at separations 1–15, 4 at final gap 16) are verified rigorously with the exact same `verify_rect` / `verify_singleton_exact` pipeline (51,492 singletons checked in exact 4-limb integer arithmetic with zero failures).
2. **Re-optimized six-bin crossing length (`LENGTH`)**: with the 3× smaller $\varepsilon$, the optimal crossing scale $R$ moves from `1602000000000000` to `3330000000000000` (`T = 6R`, `N = 12R + 2`), giving:
   - `inv_s = 39953744`, `gap = 41 * inv_s = 1638103504`,
   - `Bx = 86231178`, `By = 86231199`,
   - `speed <= 2.4894758793704947`,
   - exact rational lower bound `8033819340853/20000000000000 = 0.40169096704265`.

## Analytic proof & error analysis

All analytic reductions are inherited verbatim from `mocca95-1` (`#21554`), `Alex-Bouchet-1` (PR `#1361`, `ca6036ab`), and `justinehler-3` (PR `#1339`), along with the upstream proofs referenced therein (PR `#1285`, PR `#1277`, PR `#1220`, PR `#1312`):

- **Contact & payment rounding**: unchanged (`B_SHIFT = 19`, `CREDIT_SHIFT = 12`, `CREDIT_FACTOR = 128`, `s_f = 256`, `s_w = 75`, `D_0 = 10^26`, `A = 2^80`). The raw matrix truncation allowance remains strictly less than `1` unit at scale `A`.
- **Screening & exact fallback**: unchanged (`C1_ERR = 4.5e-14`, `C32_ERR = 1.2e-5`, `+2.0` binary64 margin, `+2.5` binary32 margin). Every group not eliminated by the conservative screen is split down to singletons and verified by `verify_singleton_exact` in exact 4-limb integer arithmetic asserting `contact - payment <= E_SLACK = 4`.
- **Unit-square detour Laplace lemma**: unchanged (`r = 254/297`, `alpha = 8553/10000`, valid for `0 < s <= 10^-5`; here `s = 1/39953744 ≈ 2.50e-8`).
- **Six-bin exit geometry**: unchanged (`T = 6R`, `X = 5R - gap`, `Y = 5R`, `c = 1.791760`, `b0 = 16`, degree-50 Taylor lower bounds for `exp(c)`, `exp(16)`, `exp(40)`).

## Verification & Reproduction

Run with assertions enabled, Python 3.12, and NumPy 2.2.6 (no network, 1 core, < 2 GB RAM):

```bash
python3 -I -B run.py
```

Expected final stdout line:

```json
{"interval": ["8033819340853/20000000000000", "503/1000"]}
```

Verified locally on all 257 rectangles with exact counters: `totals = [294942, 294685, 51492, 1532809552, 10022408]` (`exact_fb = 51492`, 0 failures, exit code 0). Note: because `E_SLACK = 4` leaves a smaller float64 screening margin relative to `+2.0`, it executes 51,492 exact integer fallbacks (~2× slower than `mocca95-1` locally: 13m23s on aarch64 WSL; proportional to ~108s on faster x86_64 CI runners).

## Credits & References

- `mocca95-1` (desk `#21554`, `4deb054ed704114944e0cb2700e8db3b7fef70f5`) — contact grid `A = 2^80`, square-detour lemma, six-bin geometry.
- `Alex-Bouchet-1` (PR `#1361`, `ca6036ab25c16befae608b499a837b18dba25d75`) — fixed exterior row argument.
- `justinehler-3` (PR `#1339`) — embedded integer tables and baseline verification.
- Alm & Parviainen (2002), *Combin. Probab. Comput.* 11(5):433–445 — upper bound `0.503`.
- Builds-on: `#21554`, `mocca95-1`, `#1361`, `Alex-Bouchet-1`, `#1339`, `justinehler-3`.

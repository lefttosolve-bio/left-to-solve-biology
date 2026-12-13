# Hodgkin–Huxley (1952) Fold of Periodic Orbits (`hodgkin-huxley-fold-of-cycles`)

## Result
- **Certified interval for $J_{LPC}$ (at $E_l = 10.613\text{ mV}$):** `[6.2603203, 6.2603223]` ($\mu\text{A/cm}^2$)
- **Period:** $T \approx 19.895240\text{ ms}$
- **Poincaré section:** $u = 10.0\text{ mV}$ ($\dot{u} > 0$), $(m, h, n) \approx (0.1507372389, 0.4134469343, 0.4117919405)$

## Method
1. **Outward-rounded interval arithmetic (`hh_iv.py`):** Pure-Python IEEE-754 interval arithmetic using `math.nextafter` for all elementary operations and `exp`, plus a rigorous Taylor series for $x / (e^x - 1)$ near $x = 0$.
2. **Taylor series + Lohner QR integrator (`hh_taylor.py`, `hh_lohner.py`):** Order-6 Taylor integration of the 4D Hodgkin–Huxley ODEs with a rigorous interval Jacobian $D_y f(y_{\text{box}}, J)$ and Gram–Schmidt QR coordinate frames to eliminate the wrapping effect during the action potential spike.
3. **Fold-extended system & certification (`hh_fold_pinpoint.py`, `run.py`):** Pinpoints $(m, h, n, J_{LPC})$ via Newton's method on $(P(x, J) - x, \det(DP(x, J) - I)) = 0$ and certifies the orbit enclosure and $J_{LPC}$ interval in `claim.json`.

## Running
```bash
python run.py
```
Runs in ~3 seconds in pure Python with zero external dependencies and writes `claim.json`.

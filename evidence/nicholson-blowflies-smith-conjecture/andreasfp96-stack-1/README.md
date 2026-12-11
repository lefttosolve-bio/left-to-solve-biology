# nicholson-blowflies-smith-conjecture: certified enclosure

Problem: https://lefttosolve.com/biology/p/nicholson-blowflies-smith-conjecture

## What `run.py` computes

`run.py` certifies global attractivity of the positive equilibrium `x* = ln(q) = c + 1` for Nicholson's blowflies delay differential equation

    x'(t) = -x(t) + q * x(t - tau) * exp(-x(t - tau)),    q = exp(c + 1),  c > 1,  tau > 0,

on a pairwise interior-disjoint union of 45 rational boxes `[c_0, c_1] x [tau_0, tau_1]` strictly contained inside the open gap between the Liz-Tkachenko-Trofimchuk (2003) global-stability boundary `exp(-tau) = c * ln((c^2 + c) / (c^2 + 1))` and the Hopf local-stability boundary `tau_c(c) = arccos(-1 / c) / sqrt(c^2 - 1)`. The certified 2D area is the exact rational point interval:

    ["108467427/100000000", "108467427/100000000"]  (area = 1.08467427).

Representative boxes in the union include:
- Box 1: `[1.00005, 1.00010] x [10.5969, 214.7703]` (`area = 0.01021`)
- Box 25: `[1.07750, 1.09500] x [3.2713, 5.9617]` (`area = 0.04708`, largest single box)
- Box 45: `[1.64000, 1.67000] x [1.3384, 1.3493]` (`area = 0.00033`)

## Mathematical proof and published theorems

For each rational box `[c_0, c_1] x [tau_0, tau_1]` and associated rational certificate parameters `(m_box, M_box, k_2, q, Omega)`, `run.py` verifies all four conditions below using exact rational arithmetic (`fractions.Fraction`) and outward-rounded interval arithmetic (`mpmath.iv` at `dps = 30`):

1. **Disjointness and gap containment:** Checks the monotone exact-rational chain `1 <= c_{0,1} < c_{1,1} <= c_{0,2} < c_{1,2} <= ... < 12/5 < 1 + sqrt(2)`, which guarantees pairwise interior-disjointness of all 45 boxes, together with strict containment in the open gap: `u(c) = c * ln(1 + (c - 1) / (c^2 + 1))` is strictly increasing on `(1, 1 + sqrt(2))` and `run.py` verifies `exp(-tau_0) < u(c_0)`, while `tau_c(c) = arccos(-1 / c) / sqrt(c^2 - 1)` is strictly decreasing on `(1, inf)` and `0 < tau_1 * sqrt(c_1^2 - 1) < pi` with `cos(tau_1 * sqrt(c_1^2 - 1)) > -1 / c_1`.
2. **Globally attracting positively invariant box `[m_box, M_box]`:** By So and Yu (1994, *Differential Equations and Dynamical Systems* 2(1), 11-18, Theorem 2.1), Rost and Wu (2007, *Proc. R. Soc. A* 463, 2655-2669, Propositions 3.3-3.4), and Liz and Rost (2010, *Nonlinear Anal. RWA* 11), positive solutions eventually enter and remain in `(m_box, M_box)` provided `f_c(x) = q * x * exp(-x)` satisfies `exp(c_1) < M_box`, `m_box < f_{c_0}(M_box)`, and (whenever `m_box < 1`) `f_{c_0}(m_box) > c_1 + 1`. Every positive solution (`phi >= 0`, `phi(0) > 0`) eventually enters and remains in `(m_box, M_box)`; shifting by `y(t) = x(t) - (c + 1)` yields `y'(t) = -y(t) - w_c(y(t - tau))` on `[m_box - (c_1 + 1), M_box - (c_0 + 1)]`.
3. **Uniform upper sector bound `0 < w_c(y)/y < k_2`:** Here `w_c(y) = (c + 1) - (c + 1 + y) * exp(-y)` and `g_c(y) = w_c(y)/y = (c + 1) * (1 - exp(-y))/y - exp(-y)`. On the shifted absorbing interval `[m_box - (c + 1), M_box - (c + 1)]`, `g_c(y) > 0` (since `f_c(x) < x*` for `x > x*`, `f_c(x) > x*` for `x in [1, x*)`, `g_c(0) = c > 1`, and whenever `m_box < 1` the certified inequality `f_{c_0}(m_box) > c_1 + 1` ensures `f_c(x) > x*` on `[m_box, 1]`), and `g_c(y)` is strictly increasing in `c` everywhere (`dg_c/dc = (1 - exp(-y))/y > 0`). `run.py` certifies `g_{c_1}(y) < k_2` across the whole shifted absorbing interval via adaptive centered-form subdivision (total 1174 subintervals), using an `N = 18` Taylor expansion near `y = 0` (`|y| <= 1`) with rigorous explicit remainder enclosures `|R_N| <= (R^N / N!) / (1 - R / (N + 1))` and `|R'_N| <= (R^{N-1} / (N - 1)!) / (1 - R / N)`.
4. **Uniform Popov-Halanay frequency condition:** Extending `w_c` linearly outside `[m_box - (c + 1), M_box - (c + 1)]` (matching the endpoint secant slopes `w_c(y_pm)/y_pm in (0, k_2)`) yields a globally sector-bounded nonlinearity `w_tilde_c` on `R` that agrees with `w_c` once the solution enters `(m_box, M_box)`. By Popov and Halanay (1962, *Autom. Remote Control* 23, 849-851; Halanay 1966, *Differential Equations: Stability, Oscillations, Time Lags*, Academic Press, Ch. 4; Desoer and Vidyasagar 1975, *Feedback Systems: Input-Output Properties*, Ch. V), the shifted Lurie/Popov delay system is globally asymptotically stable uniformly over the box (yielding `y(t) -> 0` as `t -> inf`) whenever there exist `q > 0` and `Omega > 0` with `q < 1 / k_2 < 1` and `N(tau, w) = (1 + w^2) / k_2 + (1 + q * w^2) * cos(w * tau) - (1 - q) * w * sin(w * tau) > 0` for all `tau in [tau_0, tau_1]` and `w >= 0`.
   - The unbounded tail `w >= Omega` is discharged via exact rational inequalities `0 < q < 1 / k_2 < 1` and `k_2^2 * (1 + q^2 * Omega^2) < 1 + Omega^2`.
   - The compact rectangle `[tau_0, tau_1] x [0, Omega]` is certified via adaptive 2D centered-form branch-and-bound combined with `tau`-monotonicity (`dN/dtau <= 0` reduces a strip to its upper endpoint `tau_1`; total 11798 subrectangles across all 45 boxes).

## Error accounting, parameters, and runtime

- **Precision and error bounds:** All rational geometry, disjointness, total area summation, and high-frequency Popov inequalities are evaluated in exact `fractions.Fraction`. All transcendental operations, interval derivatives, centered forms, and Taylor remainders use outward-rounded `mpmath.iv` with `mp.iv.dps = 30`.
- **Parameters and runtime:** Zero external data dependencies; 45 boxes with hardcoded exact rational endpoints and certificate parameters `(m_box, M_box, k_2, q, Omega)` verified end-to-end inside the Docker sandbox in ~23.4 seconds.


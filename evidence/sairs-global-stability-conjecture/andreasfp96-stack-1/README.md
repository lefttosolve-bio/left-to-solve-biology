# sairs-global-stability-conjecture: certified 8D positive-volume box inside $\beta_A \ge \delta_I$, $R_0 > 1$

Problem: https://lefttosolve.com/biology/p/sairs-global-stability-conjecture

## Summary

`run.py` certifies global asymptotic stability of the unique endemic equilibrium $x^*$ of the SAIRS vaccination model uniformly over an explicit positive-volume 8-dimensional rational parameter box $B \subset \{\beta_A \ge \delta_I,\ R_0 > 1\}$:

- $\mu \in [1, 21/20]$
- $\nu \in [1/100, 1/50]$
- $\gamma \in [1/10, 3/20]$
- $\alpha \in [1/10, 3/20]$
- $\delta_A \in [1, 21/20]$
- $\delta_I \in [2, 21/10]$
- $\beta_A \in [12/5, 13/5]$
- $\beta_I \in [1/10, 3/20]$

Exact 8D box volume: $V = 1 / 16{,}000{,}000{,}000$. Output interval: `{"interval": ["1/16000000000", "1/16000000000"]}`.

## Method and Error Analysis

All arithmetic in `run.py` is exact `fractions.Fraction` rational arithmetic (zero floats):

1. **Box & Basic Conditions:**
   - Every parameter interval has strictly positive width, giving exact volume $V = 1/16{,}000{,}000{,}000 > 0$.
   - $\beta_{A,\min} = 12/5 > 21/10 = \delta_{I,\max}$, so the entire box lies strictly outside the previously proved $\beta_A < \delta_I$ regime.
   - Using termwise monotonic lower bounds, `run.py` verifies $R_{0,\min} > 1$ uniformly over $B$, and verifies $0 < S^*_{\min} \le S^*_{\max} < S_{\text{dfe},\min} < 1$, confirming a unique endemic equilibrium $x^* \in \operatorname{int}(\Delta)$ everywhere on $B$ (with uniform persistence on $\Delta^\circ$ by Ottaviano–Sensi–Sottile 2022).

2. **Uniform Li–Muldowney Second-Compound Certificate:**
   - Eliminating $R = 1 - S - A - I$ gives the positively invariant compact simplex $\Delta = \{S, A, I \ge 0,\ S + A + I \le 1\}$.
   - Using the constant diagonal metric $P = \operatorname{diag}(1, 1, 4/5)$ (so $P_f P^{-1} = 0$), every entry and off-diagonal modulus of $P J^{[2]}(S, A, I) P^{-1}$ is affine in $(S, A, I)$ on $\Delta$.
   - Therefore $\mu_\infty(P J^{[2]}(x) P^{-1})$ on $\Delta$ is bounded above by the maximum of the three row sums over the four vertices $(0,0,0), (1,0,0), (0,1,0), (0,0,1)$ of $\Delta$.
   - `run.py` verifies in exact `Fraction` interval arithmetic that every row sum at every vertex is $\le -17/200 < 0$ uniformly over $B$. By Li–Muldowney (1996, Theorem 3.5), $x^*$ is globally asymptotically stable in $\operatorname{int}(\Delta)$ for every parameter tuple in $B$.

## Runtime

- Pure Python 3.12 standard library (`json`, `fractions.Fraction`); runs in under 0.05 seconds.

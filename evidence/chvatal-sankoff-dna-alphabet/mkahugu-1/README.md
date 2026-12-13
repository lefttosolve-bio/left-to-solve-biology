# Rigorous Upper Bound: gamma_4 <= 28656/42217 (~0.678778691049)

## Result

For independent uniformly random strings X_n, Y_n over the 4-letter DNA alphabet {A, C, G, T}, the Chvatal-Sankoff constant gamma_4 = lim_{n -> inf} E[LCS(X_n, Y_n)] / n satisfies the rigorous upper bound:

    gamma_4 <= 28656 / 42217 = 0.678778691049...

This strictly improves the best previously claimed upper bound of 0.678861544257 (Kirschenman 2026, 282.7M states) by 82.85 ppm (-0.000082853208), while using 51.4x fewer states (5.5M vs 282.7M) and certifying from scratch inside the OMA CI sandbox (`python:3.12-slim`, `numpy==2.2.6`, `mpmath==1.3.0`, 1 CPU, 2 GiB RAM, 600s timeout, no network).

## Method

1. **Adaptive Automaton Covering & S_4-Canonicalization:** We construct an adaptive finite-state automaton M_adapt (N = 5,500,000 states, E = 50,879,785 transitions, base uniform budget B = 12, window cap h_max = 9) whose accepted language covers all valid common-subsequence match-sequence decompositions over {A, C, G, T}. States are reduced via exact S_4 alphabet-relabeling canonicalization and local bisimulation, with greedy priority expansion guided by left- and right-Perron eigenvector sensitivity.
2. **Exact Zero-Float Verification:** Floating-point power iteration is used only to propose a positive integer eigenvector v in {1, ..., 2^32 - 1}^N and rational parameters (z, alpha) = (63/100, 78031/20000). Certification itself uses zero floating-point arithmetic:
   - **Exact 128-bit Perron Inequality:** For every state s in {0, ..., N - 1}, we verify the strict integer inequality
     `W_I * sum_{t in ins(s)} v_t + W_M * sum_{t in mat(s)} v_t < D * v_s`
     using exact split-64 `uint64 x uint64 -> (hi, lo)` 128-bit arithmetic with full carry propagation, proving spectral radius rho(A(z, alpha)) < 1.
   - **Exact Generating-Function Decay Bound:** We verify f(U, z, alpha) < 1 at U = 28656/42217 using exact rational arithmetic (`fractions.Fraction`) and 50-digit `mpmath` interval-margin checks.

By the transfer-matrix / generating-function argument (Dancik 1994; Lueker 2009; Kirschenman 2026), rho(A(z, alpha)) < 1 and f(U, z, alpha) < 1 together imply gamma_4 <= U = 28656/42217.

## Reproduction

Run with no arguments in the OMA sandbox (`python:3.12-slim` with `numpy==2.2.6` and `mpmath==1.3.0`, 1 CPU, 2 GiB RAM):

```bash
python3 run.py
```

Observed OMA sandbox certification (`python:3.12-slim`, `numpy==2.2.6`, `mpmath==1.3.0`, 1 CPU, 2 GiB RAM, 0 GPUs):
- **Wall-clock time:** 326.91s (54.5% of 600s limit; build 288.02s, exact split-64 verification 1.32s)
- **Peak RSS:** 1242.29 MB (60.7% of 2 GiB limit)
- **Certified parameters:** N = 5,500,000, E = 50,879,785, z = 63/100, alpha = 78031/20000, min relative slack = 7.668e-06
- **Final stdout line:** `{"interval": ["0", "28656/42217"]}`

For a quick sanity check (<1s), run `python3 run.py --mode self-test`, which deterministically emits `{"interval": ["0", "281/406"]}`.

# Certified axis time constant for exponential first-passage percolation

The interval is [0.300175324662, 0.503]. Its lower endpoint strictly improves the published lower bound **0.30** of Alm and Parviainen, *Combinatorics, Probability and Computing* 11 (2002), 433–445. The upper endpoint is their stated bound, **0.503**, retained unchanged. Credit to @bigdegenenergy.

## Finite certificate

Write a = 79/25 and lambda = 3833/1000. Weight each step by a raised to its horizontal displacement. Use all 10-step self-avoiding direction words as states. Append a step only if the resulting 11-step word is self-avoiding, then drop the first step to obtain the successor state. Every globally self-avoiding path of length at least 10 is represented by its initial state and successive appends. The converse is not needed: forgetting old vertices may admit extra walks, and all weights are nonnegative.

If A is the integer transition matrix with append weights (6241, 625, 1975, 1975) for right, left, up and down respectively, the weighted transition matrix is B = A/1975. The program generates the states and transitions from lattice coordinates, and constructs a positive integer vector v by 20 iterations of the entrywise update floor(Av/9543) + 1 starting with all entries 10^8. It then checks, exactly and in every coordinate, that 1000 Av < 4833 * 1975 v. No convergence assumption about the iteration is used. Thus M = B/(1 + lambda) is nonnegative and Mv <= qv for q = max_i (Mv)_i/v_i < 1.

## Why the certificate gives a time-constant bound

Let w be the column vector of tilted weights of the 10-step prefixes, divided by (1 + lambda)^10. For paths of length 10 + k, the sum of tilted weights times (1 + lambda)^(-10-k), over all actual self-avoiding paths from the origin, is bounded above by w^T M^k 1. Because 1 <= c v with c = 1/min_i v_i, this is at most c w^T v q^k. In particular the sum over all lengths at least 10 is bounded by a finite constant C independent of the target.

For n >= 10, whenever T(0, n e1) < t n there exists a finite path with passage time < t n; loop erasure gives a self-avoiding one with no larger time. Such a path has length m >= n and tilted weight a^n. Its m edges are distinct, so its time S satisfies E[exp(-lambda S)] = (1 + lambda)^(-m) by independence and the Exp(1) Laplace transform. Markov's inequality and the path union bound give P(T(0, n e1) < t n) <= C exp(n(lambda t - log a)). For any t < log(a)/lambda these probabilities are summable. Borel–Cantelli, applied along a countable sequence of such t tending to log(a)/lambda, proves the claimed lower bound using the axis time-constant limit.

For z = (a - 1)/(a + 1) = 27/52, the identity log(a) = 2 sum_{k>=0} z^(2k+1)/(2k+1) follows by integrating the geometric series for 2/(1-z^2) from 0 to z. All terms are positive. The program takes the first 12 terms in exact rational arithmetic, divides by lambda, and rounds downward to 12 decimal places.

## Reproduction and runtime

Run `python3 run.py` in Python 3.12. It uses only the standard library and recomputes the certificate without reading `claim.json`. The graph has 44,100 states and 120,292 transitions; the witness requires 21 sparse matrix-vector products including the final check. The calculation takes roughly a second or less on one CPU and uses only tens of MiB of memory. Progress and timing go to stderr; stdout contains the final interval JSON.

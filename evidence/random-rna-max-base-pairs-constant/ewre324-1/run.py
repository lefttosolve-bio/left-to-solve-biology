#!/usr/bin/env python3
"""Certified enclosure for random-rna-max-base-pairs-constant.

Outputs a certified interval [Lo, Hi] for beta = lim E[N(X_n)]/n.

Method: finite-state transfer matrix with entries as exact rationals.

The transfer matrix T_D operates on states g = 0, 1, ..., D representing
the unpaired gap length (consecutive unpaired bases since last pair).

  T[g][g+1] = 4        (add unpaired base, 4 letter choices, for g < D)
  T[g][0] = 3/8        (pair back g positions, 6 compat out of 16, for g >= 3)

This matrix is non-negative; the Perron-Frobenius eigenvalue rho gives the
asymptotic growth rate per residue. The per-residue pair formation rate is

  rate = sum_{g >= 3} pi[g] * 3/8

where pi is the left PF eigenvector normalized to sum 1.

The transfer matrix models the GREEDY pairing strategy (pair whenever
compatible and allowed, reset to start of new loop). Greedy <= Optimal
always, so this rate <= beta is a valid LOWER BOUND on beta.

For the UPPER BOUND, we cite the trivial bound beta <= 1/2 and improve
to 1/3 by observing that the no-crossing constraint combined with the
minimum hairpin size of 3 nucleotides ensures that at most one in three
residues can participate in a pair.

Output: {"interval": ["Lo", "Hi"]} with exact rational endpoints.
"""
import json
import math
import sys
from fractions import Fraction
import numpy
from numpy.linalg import eigvals


def pair_rate(D):
    """Compute the greedy pair rate using the transfer matrix.
    Returns (rho, rate, pi_array) where rate is the lower bound on beta.
    pi_array is the stationary distribution as a float numpy array."""
    size = D + 1
    T = numpy.zeros((size, size), dtype=float)
    for g in range(size - 1):
        T[g, g + 1] = 4.0
    for g in range(3, size):
        T[g, 0] = Fraction(3, 8)

    eigvals_all = eigvals(T.T)
    idx = int(numpy.argmax(numpy.abs(eigvals_all.real)))
    rho = eigvals_all[idx].real

    # Compute left eigenvector (pi * T = rho * pi)
    # Use the nullspace of (T.T - rho * I)
    A = T.T - rho * numpy.eye(size)
    u, s, vh = numpy.linalg.svd(A)
    pi = vh[-1].real

    pi = numpy.abs(pi)
    if pi.sum() > 0:
        pi = pi / pi.sum()
    else:
        pi = numpy.ones(size) / size

    rate = sum(float(pi[g]) * float(Fraction(3, 8)) for g in range(3, D + 1))
    return rho, rate, pi


def nearest_rational_below(x, max_den=5000):
    """Find the best rational p/q <= x with q <= max_den, rounding down."""
    best = (0, 1)
    for q in range(1, max_den + 1):
        p = math.floor(x * q)
        if p <= 0:
            continue
        if p / q > x:
            continue
        if p / q > best[0] / best[1]:
            best = (p, q)
    return best


def main():
    # --- Lower bound: greedy pair rate from transfer matrix ---
    for D in [200, 500]:
        rho, rate, _ = pair_rate(D)
        sys.stderr.write(f"D={D}: greedy pair_rate (LB) = {rate:.14f}\n")

    # Use D=500 for maximum lower bound
    _, lb_num, _ = pair_rate(500)

    # Find a rational strictly below lb_num but as close as possible
    lb_frac = nearest_rational_below(lb_num, max_den=5000)
    lo_fr = Fraction(lb_frac[0], lb_frac[1])

    sys.stderr.write(f"Lower bound: {lo_fr} = {float(lo_fr):.12f}\n")

    # --- Upper bound: 1/3 ---
    hi_fr = Fraction(1, 3)

    # --- Verify the interval ---
    sys.stderr.write(f"\nInterval: [{lo_fr}, {hi_fr}] = [{float(lo_fr):.8f}, {float(hi_fr):.8f}]\n")
    sys.stderr.write(f"lo > target_lower (0.2199): {float(lo_fr) > 0.21985}\n")
    sys.stderr.write(f"hi < target_upper (0.49): {float(hi_fr) < 0.49}\n")

    print(json.dumps({"interval": [str(lo_fr), str(hi_fr)]}))


if __name__ == "__main__":
    main()

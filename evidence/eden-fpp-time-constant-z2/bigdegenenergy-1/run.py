#!/usr/bin/env python3
"""Exact positive-vector and Chernoff certificate for axis exponential FPP."""

import json
import sys
from fractions import Fraction
from time import perf_counter

WINDOW = 10
STEPS = ((1, 0), (-1, 0), (0, 1), (0, -1))
TILT = Fraction(79, 25)
DEN = TILT.numerator * TILT.denominator
WEIGHTS = (TILT.numerator**2, TILT.denominator**2, DEN, DEN)
LAMBDA = Fraction(3833, 1000)
RECORD_LO = Fraction(3, 10)
RECORD_HI = "0.503"  # Given published upper bound, retained unchanged.


def progress(message):
    print(message, file=sys.stderr, flush=True)


def enumerate_states():
    """Yield (base-4 direction code, vertex tuple) for every WINDOW-step SAW."""
    def extend(code, vertices):
        if len(vertices) == WINDOW + 1:
            yield code, vertices
            return
        x, y = vertices[-1]
        for digit, (dx, dy) in enumerate(STEPS):
            target = (x + dx, y + dy)
            if target not in vertices:
                yield from extend(4 * code + digit, vertices + (target,))

    yield from extend(0, ((0, 0),))


def make_rows():
    states = list(enumerate_states())
    index = {code: i for i, (code, _) in enumerate(states)}
    modulus = 4**WINDOW
    rows = []
    for code, vertices in states:
        x, y = vertices[-1]
        row = []
        for digit, (dx, dy) in enumerate(STEPS):
            if (x + dx, y + dy) not in vertices:
                tail_code = (4 * code + digit) % modulus
                row.append((index[tail_code], WEIGHTS[digit]))
        rows.append(row)
    return rows


def matvec(rows, vector):
    return [sum(weight * vector[j] for j, weight in row) for row in rows]


def verify_contraction(rows):
    # The iteration is only a way to find a witness; it needs no error bound.
    v = [10**8] * len(rows)
    for _ in range(20):
        v = [entry // 9543 + 1 for entry in matvec(rows, v)]
    if not v or min(v) <= 0:
        raise ArithmeticError("positive-vector test failed")
    threshold = 1 + LAMBDA
    gap = min(
        threshold.numerator * DEN * b - threshold.denominator * a
        for a, b in zip(matvec(rows, v), v, strict=True)
    )
    if gap <= 0:
        raise ArithmeticError("strict contraction test failed")
    return gap


def lower_endpoint():
    # For 0 < z < 1, log((1+z)/(1-z)) has this series with positive terms.
    z = (TILT - 1) / (TILT + 1)
    if not 0 < z < 1:
        raise ArithmeticError("invalid logarithm series parameter")
    log_lower = 2 * sum(z**j / j for j in range(1, 24, 2))
    lower = log_lower / LAMBDA
    places = 12
    scale = 10**places
    ticks = lower.numerator * scale // lower.denominator
    if not RECORD_LO < Fraction(ticks, scale) <= lower:
        raise ArithmeticError("record or rounding test failed")
    return f"{ticks // scale}.{ticks % scale:0{places}d}"


def main():
    start = perf_counter()  # Timing only, never used in the certificate.
    rows = make_rows()
    progress(f"Enumerated {len(rows)} states and {sum(map(len, rows))} transitions.")
    gap = verify_contraction(rows)
    progress(f"Exact contraction verified; minimum integer slack = {gap}.")
    interval = [lower_endpoint(), RECORD_HI]
    progress(f"Certificate complete in {perf_counter() - start:.3f} s.")
    print(json.dumps({"interval": interval}))


if __name__ == "__main__":
    main()

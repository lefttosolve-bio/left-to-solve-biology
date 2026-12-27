"""Exact certificate for the uniform K=1 NK growth constant."""

import json
from fractions import Fraction
from math import comb


def apply_operator(polynomial):
    """Integrate F_2(x+y) p(y) over 0 <= y <= 1 in the monomial basis."""
    result = [Fraction(0)] * (len(polynomial) + 3)
    for k, coefficient in enumerate(polynomial):
        # Integrate (x+y)^2/2 - (x+y-1)^2 over the full interval.
        result[0] += coefficient * (
            -Fraction(1, 2 * (k + 3)) + Fraction(2, k + 2) - Fraction(1, k + 1)
        )
        result[1] += coefficient * (Fraction(2, k + 1) - Fraction(1, k + 2))
        result[2] -= coefficient / (2 * (k + 1))
        # Add back the squared term on y <= 1-x, where F_2 is quadratic.
        correction = 2 * coefficient / ((k + 1) * (k + 2) * (k + 3))
        for j in range(k + 4):
            result[j] += (-1) ** j * comb(k + 3, j) * correction
    return result


def inner_product(left, right):
    """Integrate the product of two monomial-basis polynomials on [0,1]."""
    return sum(
        a * b / (i + j + 1)
        for i, a in enumerate(left)
        for j, b in enumerate(right)
    )


def bernstein_coefficients(polynomial):
    """Convert exactly to the Bernstein basis on [0,1]."""
    degree = len(polynomial) - 1
    scaled = [coefficient / comb(degree, k) for k, coefficient in enumerate(polynomial)]
    return [sum(comb(i, k) * scaled[k] for k in range(i + 1)) for i in range(degree + 1)]


def trial_polynomial():
    """Generate a rational trial function by rounded power iteration."""
    polynomial = [Fraction(1)]
    scale = 10**90
    for _ in range(75):
        image = apply_operator(polynomial)
        polynomial = [Fraction(round(scale * term / sum(image)), scale) for term in image]
        while polynomial[-1] == 0:
            polynomial.pop()
    return polynomial


def enclosure():
    lower = Fraction("0.5716677529049893535754244637475423549764778280370224944")
    upper = Fraction("0.5716677529049893535754244637475423549764778280370224945")
    polynomial = trial_polynomial()
    image = apply_operator(polynomial)
    quotient = inner_product(polynomial, image) / inner_product(polynomial, polynomial)
    if quotient < lower:
        raise ValueError("Rayleigh quotient is below the claimed lower endpoint")
    if min(bernstein_coefficients(polynomial)) <= 0:
        raise ValueError("Trial function is not certified strictly positive")
    padded = polynomial + [Fraction(0)] * (len(image) - len(polynomial))
    residual = [upper * a - b for a, b in zip(padded, image)]
    if min(bernstein_coefficients(residual)) < 0:
        raise ValueError("Pointwise upper bound is not certified")
    return lower, upper


if __name__ == "__main__":
    lo, hi = enclosure()
    print(json.dumps({"interval": [str(lo), str(hi)]}))

"""Exact bounds for uniform and Gaussian one-neighbour NK models."""

import json
from fractions import Fraction
from math import comb, factorial


def uniform_apply_operator(poly):
    result = [Fraction(0)] * (len(poly) + 3)
    for j, coefficient in enumerate(poly):
        result[0] += coefficient * (Fraction(2, j + 2) - Fraction(1, j + 1)
                                    - Fraction(1, 2 * (j + 3)))
        result[1] += coefficient * (Fraction(2, j + 1) - Fraction(1, j + 2))
        result[2] -= coefficient / (2 * (j + 1))
        scale = 2 * coefficient / ((j + 1) * (j + 2) * (j + 3))
        for i in range(j + 4):
            result[i] += scale * (-1)**i * comb(j + 3, i)
    return result


def bernstein_coefficients(poly):
    degree = len(poly) - 1
    return [sum(poly[i] * Fraction(comb(j, i), comb(degree, i))
                for i in range(j + 1)) for j in range(degree + 1)]


def uniform_inner_product(left, right):
    return sum(a * b / (i + j + 1)
               for i, a in enumerate(left) for j, b in enumerate(right))


def uniform_interval():
    trial = [Fraction(1)]
    for _ in range(18):
        trial = uniform_apply_operator(trial)
        normalization = sum(trial)
        trial = [coefficient / normalization for coefficient in trial]
    image = uniform_apply_operator(trial)
    trial += [Fraction(0)] * (len(image) - len(trial))
    trial_bernstein = bernstein_coefficients(trial)
    assert min(trial_bernstein) > 0

    lower = uniform_inner_product(trial, image) / uniform_inner_product(trial, trial)
    upper = max(a / b for a, b in zip(bernstein_coefficients(image), trial_bernstein))
    scale = 10**14
    lower_numerator = (scale * lower).__floor__()
    upper_numerator = (scale * upper).__ceil__()
    assert upper_numerator - lower_numerator <= 100
    # Absolute error rate for the expected peak count on a finite ring.
    lower_decimal = Fraction(lower_numerator, scale)
    assert 4 * (Fraction(1, 3) - lower_decimal**2) < Fraction("0.162")**2
    return [f"0.{lower_numerator:014d}", f"0.{upper_numerator:014d}"]


def arctangent_bounds(inverse):
    # The alternating series is between a prefix ending negative and the
    # next prefix ending positive.
    partial = sum(Fraction((-1)**k, (2*k + 1) * inverse**(2*k + 1)) for k in range(32))
    return partial, partial + Fraction(1, 65 * inverse**65)


def kernel_constant_bounds():
    a_low, a_high = arctangent_bounds(5)
    b_low, b_high = arctangent_bounds(239)
    pi_low = 16*a_low - 4*b_high
    pi_high = 16*a_high - 4*b_low
    low = Fraction("0.199471140200716338969973029967")
    high = low + Fraction(1, 10**30)
    assert 8*pi_high*low**2 < 1 < 8*pi_low*high**2
    return low, high


def matrix_moments(degree, constant):
    moments = [Fraction(0)] * (2*degree + 1)
    moments[0] = Fraction(1, 2)
    for s in range(degree):
        moments[2*s + 1] = (-1)**s * constant * Fraction(factorial(2*s), factorial(s)*8**s)
    return [[moments[m+n] for n in range(degree + 1)] for m in range(degree + 1)]


def gaussian_apply_operator(matrix, norms, vector):
    return [sum(moment * coefficient for moment, coefficient in zip(row, vector)) / norm
            for row, norm in zip(matrix, norms)]


def gaussian_inner_product(norms, left, right):
    return sum(norm * a * b for norm, a, b in zip(norms, left, right))


def gaussian_interval():
    degree = 48
    norms = [factorial(n) for n in range(degree + 1)]
    constant, constant_high = kernel_constant_bounds()
    matrix = matrix_moments(degree, constant)
    hs_squared = sum(moment**2 / (norms[m] * norms[n])
                     for m, row in enumerate(matrix) for n, moment in enumerate(row))
    truncation = Fraction(5, 10**14)
    assert 0 < Fraction(1, 3) - hs_squared < truncation**2
    rounding = (constant_high - constant) / constant

    # Hermite expansion coefficients in the unnormalized basis. The
    # rounded iterations only choose the trial vector.
    vector = [Fraction(1)] + [Fraction(0)] * degree
    trial_scale = 10**48
    for _ in range(26):
        image = gaussian_apply_operator(matrix, norms, vector)
        vector = [Fraction(round(trial_scale * value / image[0]), trial_scale) for value in image]
    image = gaussian_apply_operator(matrix, norms, vector)
    norm_squared = gaussian_inner_product(norms, vector, vector)
    rayleigh = gaussian_inner_product(norms, vector, image) / norm_squared
    residual = [a - rayleigh*b for a, b in zip(image, vector)]
    variance = gaussian_inner_product(norms, residual, residual) / norm_squared
    second_eigenvalue_bound = Fraction(1, 10)
    assert rayleigh > second_eigenvalue_bound
    assert hs_squared - rayleigh**2 < second_eigenvalue_bound**2

    lower = rayleigh - rounding
    upper = rayleigh + variance / (rayleigh - second_eigenvalue_bound) + rounding + truncation
    scale = 10**15
    lower_numerator = (scale * lower).__floor__()
    upper_numerator = (scale * upper).__ceil__()
    assert upper_numerator - lower_numerator <= 10**9
    # Absolute error rate for the expected peak count on a finite ring.
    assert 4 * (Fraction(1, 3) - Fraction(lower_numerator, scale)**2) < Fraction("0.174")**2
    return [f"0.{lower_numerator:015d}", f"0.{upper_numerator:015d}"]


if __name__ == "__main__":
    print(json.dumps({"uniform_k1_interval": uniform_interval()}))
    print(json.dumps({"interval": gaussian_interval()}))

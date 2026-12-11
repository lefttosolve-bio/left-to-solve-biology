"""Exact suppressor certificates for ell-graphs under Birth-death updating.

For every even order from 6 through 42, reconstruct the fixation probability
as a rational function and certify that it is strictly below the Moran value
for every fitness r > 1, by an exact nonnegative coefficient check.
"""
import json
import sys
from fractions import Fraction
from itertools import product
from math import gcd, isqrt
from random import Random

MAX_ORDER = 42


def canonical(state):
    i, j, a, b = state
    return min(state, (j, i, b, a))


def equations(n):
    """Symmetry-reduced Birth-death rates on ell_{2n+2}.

    Groups are (half A, half B, tip a, tip b). Each core vertex has degree 2n
    and each tip has degree n+1, so weights n+1 and 2n clear the common
    factor 2n(n+1) from 1/degree. Absorption is recorded as destination -1.
    """
    sizes = (n, n, 1, 1)
    # A meets A, B and a; B meets A, B and b; a meets A and b; b meets B and a.
    adjacent = ((0, 1, 2), (0, 1, 3), (0, 3), (1, 2))
    weight = (n + 1, n + 1, 2 * n, 2 * n)
    states = sorted(
        {canonical(s) for s in product(*(range(k + 1) for k in sizes))},
        key=lambda s: (sum(s), s),
    )[1:-1]
    index = {s: k for k, s in enumerate(states)}
    rows = []
    for state in states:
        directions = []
        for step in (-1, 1):
            rates = {}
            for group in range(4):
                targets = state[group] if step < 0 else sizes[group] - state[group]
                parents = sum(
                    weight[other] * (sizes[other] - state[other] if step < 0 else state[other])
                    for other in adjacent[group]
                )
                if targets and parents:
                    dest = list(state)
                    dest[group] += step
                    key = index.get(canonical(tuple(dest)), -1)
                    rates[key] = rates.get(key, 0) + targets * parents
            directions.append(rates)
        common = gcd(*(v for rates in directions for v in rates.values()))
        down, up = ({k: v // common for k, v in rates.items()} for rates in directions)
        rows.append((sum(down.values()), down, sum(up.values()), up))
    singletons = (index[canonical((1, 0, 0, 0))], index[canonical((0, 0, 1, 0))])
    return rows, singletons


def berlekamp_massey(values, modulus):
    """Minimal recurrence modulo a Mersenne number 2^bits - 1."""
    bits = modulus.bit_length()
    current, previous = [1], [1]
    length, shift, inverse = 0, 1, 1
    for t, value in enumerate(values):
        window = values[t - length:t]
        discrepancy = value
        for coeff, sample in zip(current[1:], reversed(window)):
            discrepancy += coeff * sample
        discrepancy %= modulus
        if discrepancy == 0:
            shift += 1
            continue
        scale = -discrepancy * inverse % modulus
        old = current.copy() if 2 * length <= t else None
        current.extend([0] * max(0, len(previous) + shift - len(current)))
        for j, coeff in enumerate(previous, shift):
            entry = current[j] + scale * coeff
            entry = (entry & modulus) + (entry >> bits)
            current[j] = entry - modulus if entry >= modulus else entry
        if old is not None:
            previous, length, shift = old, t + 1 - length, 1
            inverse = pow(discrepancy, -1, modulus)
        else:
            shift += 1
    return current


def propose_denominator(rows):
    """Propose det(L) times the minimal polynomial of L^{-1}U. Verified later."""
    size = len(rows)
    det_l = 1
    for diagonal, _, _, _ in rows:
        det_l *= diagonal
    target_bits = det_l.bit_length() + 2 * size + 32
    bits = next(k for k in range(target_bits, 2 * target_bits) if all(k % i for i in range(2, isqrt(k) + 1)))
    modulus = 2**bits - 1
    down_rows = [[(j, w) for j, w in down.items() if j >= 0] for _, down, _, _ in rows]
    up_rows = [[(j, w) for j, w in up.items() if j >= 0] for _, _, _, up in rows]
    rng = Random(1349)
    left = [rng.randrange(1, 10000) for _ in rows]
    vector = [rng.randrange(1, 10000) for _ in rows]
    inverse = [(-pow(modulus, -1, diagonal) if diagonal > 1 else 0) for diagonal, _, _, _ in rows]
    samples = []
    for _ in range(2 * size + 1):
        samples.append(sum(a * b for a, b in zip(left, vector)) % modulus)
        nxt = []
        for i, (diagonal, _, up_sum, _) in enumerate(rows):
            total = (
                sum(w * vector[j] for j, w in up_rows[i])
                - up_sum * vector[i]
                + sum(w * nxt[j] for j, w in down_rows[i])
            ) % modulus
            nxt.append((total + (total * inverse[i] % diagonal) * modulus) // diagonal)
        vector = nxt
    coeff = [(c * det_l) % modulus for c in berlekamp_massey(samples, modulus)]
    return [c - modulus if 2 * c > modulus else c for c in coeff]


def fixation_polynomials(n, rows, singletons, denominator):
    """Solve (L + r U) F = r b Q degree by degree. Return numerator and (n+1)Q."""
    previous = [0] * len(rows)
    numerator = []
    for degree in range(len(denominator) + 1):
        current = []
        for i, (diagonal, down, up_sum, up) in enumerate(rows):
            rhs = sum(w * current[j] for j, w in down.items() if j >= 0) - up_sum * previous[i]
            rhs += sum(w * previous[j] for j, w in up.items() if j >= 0)
            if degree:
                rhs += up.get(-1, 0) * denominator[degree - 1]
            value, remainder = divmod(rhs, diagonal)
            if remainder:
                raise ArithmeticError("nonintegral numerator coefficient")
            current.append(value)
        numerator.append(n * current[singletons[0]] + current[singletons[1]])
        previous = current
    if any(previous):
        raise ArithmeticError("nonzero residual past the proposed degree")
    return numerator[:-1], [(n + 1) * c for c in denominator]


def shift_to_excess(poly):
    """Substitute r = 1 + t by exact Horner accumulation."""
    acc = []
    for coeff in reversed(poly):
        acc = [a + b for a, b in zip([0] + acc, acc + [0])]
        acc[0] += coeff
    return acc


def certify(n, rows, singletons, denominator):
    numerator, cleared = fixation_polynomials(n, rows, singletons, denominator)
    if min(shift_to_excess(cleared)) <= 0:
        raise ArithmeticError("denominator is not positive for every r > 0")
    order = 2 * n + 2
    gap = [0] * (len(numerator) + order - 1)
    for degree, (num, den) in enumerate(zip(numerator, cleared)):
        gap[degree + order - 1] += den
        for j in range(order):
            gap[degree + j] -= num
    shifted = shift_to_excess(gap)
    if shifted[0] != 0 or min(shifted) < 0 or max(shifted) == 0:
        raise ArithmeticError("the fixation gap is not strictly positive for every r > 1")
    return numerator, cleared, shifted


def check_labeled_transitions(n, rows):
    """Match the lumped rates against every edge of the labeled chain, for n <= 6."""
    order = 2 * n + 2
    edges = [(i, j) for i in range(2 * n) for j in range(i)]
    edges += [(i, 2 * n + i // n) for i in range(2 * n)]
    edges.append((2 * n, 2 * n + 1))
    degree = [0] * order
    for i, j in edges:
        degree[i] += 1
        degree[j] += 1
    half = (1 << n) - 1
    counts = [
        canonical(((s & half).bit_count(), ((s >> n) & half).bit_count(), (s >> (2 * n)) & 1, (s >> (2 * n + 1)) & 1))
        for s in range(1 << order)
    ]
    classes = sorted(set(counts), key=lambda s: (sum(s), s))[1:-1]
    index = {s: i for i, s in enumerate(classes)}
    folded = [index.get(s, -1) for s in counts]
    weights = [2 * n * (n + 1) // d for d in degree]
    for state in range(1, (1 << order) - 1):
        up, down = {}, {}
        for i, j in edges:
            bit_i, bit_j = (state >> i) & 1, (state >> j) & 1
            if bit_i == bit_j:
                continue
            mutant, resident = (i, j) if bit_i else (j, i)
            gain = folded[state ^ (1 << resident)]
            loss = folded[state ^ (1 << mutant)]
            up[gain] = up.get(gain, 0) + weights[mutant]
            down[loss] = down.get(loss, 0) + weights[resident]
        common = gcd(*up.values(), *down.values())
        _, reduced_down, _, reduced_up = rows[folded[state]]
        if reduced_down != {k: v // common for k, v in down.items()} or reduced_up != {k: v // common for k, v in up.items()}:
            raise ArithmeticError("lumped rates disagree with the labeled chain")


def verify_order(order):
    n = (order - 2) // 2
    rows, singletons = equations(n)
    if order <= 14:
        check_labeled_transitions(n, rows)
    denominator = propose_denominator(rows)
    numerator, cleared, gap = certify(n, rows, singletons, denominator)
    weak = Fraction(gap[1], order * sum(cleared))
    strong = Fraction(gap[-3], cleared[-1])
    if gap[-2:] != [0, 0]:
        raise ArithmeticError("unexpected leading powers of the gap")
    if weak != Fraction(3 * (n - 1) ** 2, 2 * (n + 1) * (3 * n**3 + 22 * n**2 + 51 * n + 20)):
        raise ArithmeticError("derivative at neutrality does not match the closed form")
    if strong != Fraction(3 * (n - 1) ** 3, 4 * n * (n + 1) ** 2 * (4 * n * n + n - 1)):
        raise ArithmeticError("large-fitness coefficient does not match the closed form")
    print(f"verified order {order}: {len(rows)} states, denominator degree {len(denominator) - 1}", file=sys.stderr, flush=True)
    return numerator, cleared


def main():
    for order in range(6, MAX_ORDER + 1, 2):
        verify_order(order)
    print(json.dumps({"interval": [str(MAX_ORDER), str(MAX_ORDER)]}))


if __name__ == "__main__":
    main()

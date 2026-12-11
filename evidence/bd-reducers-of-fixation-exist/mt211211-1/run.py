"""Exact minimum order of a loopless weighted Bd reducer and a four-vertex classification."""
from fractions import Fraction
from itertools import product
from math import lcm
import json
import random


def det(matrix):
    """Integer determinant by fraction-free elimination, including singular matrices."""
    a = [row[:] for row in matrix]
    sign = previous = 1
    for k in range(len(a) - 1):
        pivot_row = next((i for i in range(k, len(a)) if a[i][k]), None)
        if pivot_row is None:
            return 0
        if pivot_row != k:
            a[k], a[pivot_row] = a[pivot_row], a[k]
            sign = -sign
        pivot = a[k][k]
        for i in range(k + 1, len(a)):
            leading = a[i][k]
            for j in range(k + 1, len(a)):
                n = pivot*a[i][j] - leading*a[k][j]
                a[i][j], remainder = divmod(n, previous)
                if remainder:
                    raise ArithmeticError("non-exact Bareiss division")
            a[i][k] = 0
        previous = pivot
    return sign*a[-1][-1]


def cramer_sum(matrix, rhs, singletons):
    denominator = det(matrix)
    total = 0
    for j in singletons:
        replaced = [row[:j] + [value] + row[j+1:] for row, value in zip(matrix, rhs)]
        total += det(replaced)
    return total, denominator


def labeled(weights, mutant, resident, common):
    """Each jump rate equals parent fitness times its normalized outgoing weight."""
    n = len(weights)
    full = 2**n - 1
    matrix = [[0]*(full-1) for _ in range(full-1)]
    rhs = [0]*(full-1)
    for i, row in enumerate(weights):
        multiplier, rem = divmod(common, sum(row))
        assert rem == 0
        for j, weight in enumerate(row):
            if not weight:
                continue
            for mask in range(1, full):
                if ((mask >> i) ^ (mask >> j)) & 1:
                    fitness = mutant if (mask >> i) & 1 else resident
                    rate = fitness * multiplier * weight
                    k = mask - 1
                    target = mask ^ (1 << j)
                    matrix[k][k] += rate
                    if target == full:
                        rhs[k] += rate
                    elif target != 0:
                        matrix[k][target-1] -= rate
    return cramer_sum(matrix, rhs, [(1 << i)-1 for i in range(n)])


def certify_three():
    # c=1 by homogeneity. The common multiplier is polynomial in the edge weights.
    for a,b in product(range(1,20), repeat=2):
        weights = ((0,a,b), (a,0,1), (b,1,0))
        common = (a+b)*(a+1)*(b+1)
        for r in range(1,9):
            forward, d = labeled(weights, r, 1, common)
            reverse, e = labeled(weights, 1, r, common)
            assert d == e and d > 0
            assert (2*r+1)*reverse + (r+2)*forward == 3*(r+1)*d


STATES = [(i,j) for i,j in product(range(3), repeat=2) if 0 < i+j < 4]


def paired(p, q, scale, r):
    """Integer row rates. Cross-edge probabilities are p/scale and q/scale."""
    matrix = [[0]*7 for _ in STATES]
    rhs = [0]*7
    for k,(i,j) in enumerate(STATES):
        events = (
            ((i+1,j), r*(2-i)*(i*(scale-2*p) + j*q)),
            ((i-1,j), i*((2-i)*(scale-2*p) + (2-j)*q)),
            ((i,j+1), r*(2-j)*(j*(scale-2*q) + i*p)),
            ((i,j-1), j*((2-j)*(scale-2*q) + (2-i)*p)),
        )
        for target, rate in events:
            if rate:
                matrix[k][k] += rate
                if target == (2,2):
                    rhs[k] += rate
                elif target != (0,0):
                    matrix[k][STATES.index(target)] -= rate
    return cramer_sum(matrix, rhs, [STATES.index((0,1)), STATES.index((1,0))])


def gap_numerator(p, q, scale, r):
    total, d = paired(p, q, scale, r)
    return 2*r**3*d - (1+r+r*r+r**3)*total


def certify_paired():
    # Each determinant has degree at most seven in the rates and in r.
    for p,q in product(range(8), repeat=2):
        differences = [gap_numerator(p,q,1,r) for r in range(1,12)]
        assert differences[0] == 0
        derivative = Fraction()
        for order in range(1,11):
            differences = [b-a for a,b in zip(differences,differences[1:])]
            derivative += Fraction((-1)**(order-1)*differences[0], order)
        assert derivative == (512*(p-q)**2*(4*p*p-p*q+4*q*q-1)
                              *(2*(p-q)**2-p-q-1))

    for t,r in product(range(15), range(1,12)):
        h = 4*t*t+t+4
        gap = gap_numerator(4-4*t*t,8*t+1,2*h,r)
        expected = (768*r**3*(r-1)**2*(r+1)*(7*r*r+1)*(1-t)*(t+1)**2
                    *(8*t+1)*h*(4*t*t+8*t-3)**2*(188*t*t-124*t+17))
        assert gap == expected


def diamond_sextic(r):
    return (1232*r**6 + 3464*r**5 + 9557*r**4 + 4174*r**3
            + 9557*r**2 + 3464*r + 1232)


def fixation_diamond(r):
    num = r**3*(2464*r**4 + 6928*r**3 + 13437*r**2 + 7846*r + 2005)
    return num/(2*(r+1)*diamond_sextic(r))


def certify_diamond():
    weights = ((0,0,1,1), (0,0,1,1), (1,1,0,6), (1,1,6,0))
    rng = random.Random(19047)
    ratios = {Fraction(1)}
    while len(ratios) < 23:
        ratios.add(Fraction(rng.randrange(1,36), rng.randrange(1,36)))
    for r in sorted(ratios):
        num, den = labeled(weights, r.numerator, r.denominator, lcm(2,8))
        assert den > 0 and Fraction(num,4*den) == fixation_diamond(r)
        well_mixed = r**3/(1+r+r*r+r**3)
        gap = 459*r**3*(r-1)**2*(7*r*r+1)/(2*(r+1)*(r*r+1)*diamond_sextic(r))
        assert well_mixed - fixation_diamond(r) == gap


if __name__ == "__main__":
    certify_three()
    certify_paired()
    certify_diamond()
    print(json.dumps({"interval": ["1","1"]}))

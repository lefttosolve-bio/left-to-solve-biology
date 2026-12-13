"""Exact full-support CTLN witnesses at the standard parameters."""

from fractions import Fraction
from functools import reduce
from math import gcd
import json


WITNESSES = {
    9: [160, 24, 290, 128, 320, 130, 10, 272, 10],
    10: [128, 24, 10, 128, 260, 130, 35, 272, 3, 160],
    11: [130, 516, 320, 128, 41, 130, 514, 260, 514, 128, 64],
    12: [130, 24, 10, 128, 260, 130, 128, 272, 10, 41, 2048, 128],
    13: [130, 24, 10, 128, 260, 130, 0, 272, 10, 4137, 4, 128, 22],
    14: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 4, 0, 22, 260],
    15: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 4, 8192, 22, 128, 4],
    16: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 4, 8192, 22, 128, 4, 66],
    17: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 256, 66, 66],
    18: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 10, 16384, 66, 4098],
    19: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 256, 66, 66, 4098, 128],
    20: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 66, 4098, 128, 66],
    21: [130, 24, 10, 128, 260, 130, 8192, 272, 10, 4137, 65540, 128, 22, 1048704, 256, 10, 2050, 4098, 128, 262146, 130],
    22: [130, 24, 10, 128, 260, 130, 8192, 272, 10, 4137, 65540, 128, 22, 1048704, 256, 10, 2050, 4098, 128, 262146, 130, 128],
    23: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 4, 8192, 22, 128, 1048586, 81920, 66, 4098, 128, 10, 130, 128, 4098],
    24: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128],
    25: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 1048704, 4, 66, 66, 4098, 128, 66, 130, 128, 4098, 128, 2],
    26: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 2, 69634],
    27: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 4, 8192, 22, 128, 1048586, 81920, 66, 4098, 128, 10, 130, 128, 4098, 128, 67108866, 20482, 128],
    28: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 2, 69634, 4098, 2],
    29: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 2, 69634, 4098, 268435458, 128],
    30: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 268435458, 69634, 4098, 2, 128, 2],
    31: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 268435458, 69634, 4098, 1073741826, 128, 1073741826, 128],
    32: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 1073741826, 69634, 4098, 536870914, 1073741826, 128, 128, 2],
    33: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 536870914, 69634, 4098, 1073741826, 1073741826, 128, 128, 4294967298, 1081360],
    34: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 1073741826, 69634, 4098, 1073741826, 536870914, 128, 128, 4294967298, 268435504, 1049601],
    35: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 536870914, 69634, 4098, 1073741826, 1073741826, 128, 128, 4294967298, 524336, 1049601, 4294967313],
    36: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 536870914, 69634, 4098, 1073741826, 1073741826, 128, 128, 4294967298, 524336, 1049601, 4296015888, 2],
    37: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 1073741826, 69634, 4098, 1073741826, 536870914, 128, 128, 4294967298, 268435504, 1049601, 4296015888, 68719476738, 128],
    38: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 1073741826, 69634, 4098, 536870914, 1073741826, 128, 128, 4294967298, 1572880, 1049601, 4296015888, 68719476738, 128, 21],
    39: [130, 24, 10, 128, 260, 130, 128, 272, 10, 274877911081, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 1073741826, 69634, 4098, 536870914, 1073741826, 128, 128, 4294967298, 1572880, 1049601, 4296015888, 68719476738, 128, 34359738385, 130],
    40: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 274877907072, 8194, 130, 128, 4098, 128, 1073741826, 69634, 4098, 536870914, 1073741826, 128, 128, 4294967298, 1572880, 1049601, 4296015888, 68719476738, 128, 21, 130, 16],
    41: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 274877907072, 8194, 130, 128, 4098, 128, 1073741826, 69634, 4098, 536870914, 1073741826, 128, 128, 4294967298, 1572880, 1049601, 4296015888, 68719476738, 128, 21, 130, 16, 66],
    42: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 274877907072, 8194, 130, 128, 4098, 128, 1073741826, 69634, 4098, 536870914, 1073741826, 128, 128, 4294967298, 1572880, 1049601, 4296015888, 68719476738, 128, 21, 130, 16, 68719476738, 80],
    43: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 274877906948, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 1073741826, 69634, 4098, 536870914, 1073741826, 128, 128, 4294967298, 1572880, 1049601, 4296015888, 68719476738, 128, 21, 130, 16, 10, 2097168, 2199023263744],
    44: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 274877906948, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 1073741826, 69634, 4098, 536870914, 1073741826, 128, 128, 4294967298, 1572880, 1049601, 4296015888, 68719476738, 128, 21, 130, 16, 10, 2097168, 2199023263744, 128],
    45: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 274877906948, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 1073741826, 69634, 4098, 536870914, 1073741826, 128, 128, 4294967298, 1572880, 1049601, 4296015888, 68719476738, 128, 21, 130, 16, 10, 2097168, 2199023263744, 128, 4096],
    46: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 274877906948, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 1073741826, 69634, 4098, 536870914, 1073741826, 128, 128, 4294967298, 1572880, 1049601, 4296015888, 68719476738, 128, 21, 130, 16, 10, 1073741840, 8388610, 128, 4096, 128],
    47: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 274877906948, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 1073741826, 69634, 4098, 536870914, 1073741826, 128, 128, 4294967298, 1572880, 1049601, 4296015888, 68719476738, 128, 21, 130, 16, 10, 2097168, 2199023263744, 128, 4096, 128, 2199023255552],
    48: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 274877906948, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 1073741826, 69634, 4098, 536870914, 1073741826, 128, 128, 4294967298, 1572880, 1049601, 4296015888, 68719476738, 128, 21, 130, 16, 10, 2097168, 2199023263744, 128, 4096, 128, 2, 2],
    49: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 274877906948, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 1073741826, 69634, 4098, 536870914, 1073741826, 128, 128, 4294967298, 1572880, 1049601, 4296015888, 68719476738, 128, 21, 130, 16, 10, 2097168, 2199023263744, 128, 4096, 128, 2, 2199023255552, 4096],
    50: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 274877906948, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 1073741826, 69634, 4098, 536870914, 1073741826, 128, 128, 4294967298, 1572880, 1049601, 4296015888, 68719476738, 128, 21, 130, 16, 10, 2097168, 2199023263744, 128, 4096, 128, 2, 2199023255552, 4096, 128],
    51: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 274877906948, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 1073741826, 69634, 4098, 536870914, 1073741826, 128, 128, 4294967298, 1572880, 1049601, 4296015888, 68719476738, 128, 21, 130, 16, 10, 2097168, 2199023263744, 128, 4096, 128, 2, 2199023255552, 4096, 128, 128],
    52: [130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 274877906948, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 1073741826, 69634, 4098, 536870914, 1073741826, 128, 128, 4294967298, 1572880, 1049601, 4296015888, 68719476738, 128, 21, 130, 16, 10, 2097168, 2199023263744, 128, 4096, 128, 2, 2, 4096, 128, 128, 2],
}


def missing_rows(masks):
    n = len(masks)
    if not n or not any(masks):
        raise ValueError("the graph must be a nonclique")
    if any(not 0 <= row < 1 << n or row & (1 << i) for i,row in enumerate(masks)):
        raise ValueError("out-of-range bit or a self-nonedge")
    return [[j for j in range(n) if row & (1 << j)] for row in masks]


def characteristic(rows, sizes):
    """Return the monic coefficients of det(z I + Q) in descending order."""
    n = len(rows)
    # Q = I + 3(1 + N) diag(sizes). Multiplying the accumulating power
    # by Q uses one shared dense row and a few sparse row additions.
    power = [[int(i == j) for j in range(n)] for i in range(n)]
    traces = []
    coeffs = [1]
    for k in range(1,n+1):
        scaled = [[3*size*x for x in row] for size,row in zip(sizes,power)]
        dense = [sum(col) for col in zip(*scaled)]
        next_power = []
        for i,sources in enumerate(rows):
            out = [x+y for x,y in zip(power[i],dense)]
            for j in sources:
                out = [x+y for x,y in zip(out,scaled[j])]
            next_power.append(out)
        power = next_power
        traces.append(sum(power[i][i] for i in range(n)))
        total = sum((-1)**(l-1)*coeffs[k-l]*traces[l-1] for l in range(1,k+1))
        coefficient, residue = divmod(total,k)
        if residue:
            raise ArithmeticError("inexact Newton division")
        coeffs.append(coefficient)
    return coeffs


def positive_stable(coeffs):
    """Routh array with exact integer leading-entry sign checks."""
    older = coeffs[::2]
    current = coeffs[1::2]
    if len(older) > len(current):
        current.append(0)
    if older[0] <= 0 or current[0] <= 0:
        return False
    for _ in range(len(coeffs)-2):
        new = [current[0]*a - older[0]*b for a,b in zip(older[1:],current[1:])] + [0]
        if new[0] <= 0:
            return False
        divisor = reduce(gcd,new)
        older, current = current, [x//divisor for x in new]
    return True


def core_solution(rows, sizes):
    n = len(rows)
    matrix = [[Fraction(int(i==j)+3*sizes[j]*(j in rows[i])) for j in range(n)] + [Fraction(1)]
              for i in range(n)]
    for i in range(n):
        pivot = next(j for j in range(i,n) if matrix[j][i])
        matrix[i],matrix[pivot] = matrix[pivot],matrix[i]
        for j in range(i+1,n):
            scale = matrix[j][i] / matrix[i][i]
            if scale:
                matrix[j][i:] = [a-scale*b for a,b in zip(matrix[j][i:],matrix[i][i:])]
    solution = [Fraction(0)] * n
    for i in range(n-1,-1,-1):
        solution[i] = (matrix[i][-1] - sum(matrix[i][j]*solution[j] for j in range(i+1,n))) / matrix[i][i]
    if any(y <= 0 for y in solution):
        raise ArithmeticError("nonpositive equilibrium")
    if any(solution[i] + 3*sum(sizes[j]*solution[j] for j in sources) != 1
           for i,sources in enumerate(rows)):
        raise ArithmeticError("equilibrium residual")
    return solution


def certify_witness(masks):
    rows = missing_rows(masks)
    sizes = [1] * len(masks)
    equilibrium = core_solution(rows,sizes)
    if not positive_stable(characteristic(rows,sizes)):
        raise ArithmeticError("witness fails exact Routh test")
    total = 1+3*sum(equilibrium)
    print(f"order {len(masks)}: exact minimum coordinate {4*min(equilibrium)/total}",flush=True)


def determinant(matrix):
    """Bareiss fraction-free elimination with row pivoting."""
    rows = [list(row) for row in matrix]
    sign = 1
    previous_pivot = 1
    for col in range(len(rows) - 1):
        pivot_row = next(
            (row for row in range(col, len(rows)) if rows[row][col]), None
        )
        if pivot_row is None:
            return 0
        if pivot_row != col:
            rows[col], rows[pivot_row] = rows[pivot_row], rows[col]
            sign = -sign
        pivot = rows[col][col]
        for row in range(col + 1, len(rows)):
            for j in range(col + 1, len(rows)):
                value = pivot * rows[row][j] - rows[row][col] * rows[col][j]
                rows[row][j], remainder = divmod(value, previous_pivot)
                if remainder:
                    raise ArithmeticError("Bareiss division is inexact")
            rows[row][col] = 0
        previous_pivot = pivot
    return sign * rows[-1][-1]


def forward_differences(values):
    coefficients = []
    while values:
        coefficients.append(values[0])
        values = [right - left for left, right in zip(values, values[1:])]
    return coefficients


def verify_tail():
    # The growing class has a zero column in N, so the normalized
    # equilibrium solution stays fixed.
    masks = [24,4,1,32,34,3,1]
    core = [1,1,1,3,4,1]
    minimum_clone_size = 42
    rows = missing_rows(masks)
    n=len(rows)
    if any(n-1 in sources for sources in rows):
        raise ArithmeticError("expected a zero missing column")
    core_solution(rows,[*core,minimum_clone_size])
    samples = [characteristic(rows,[*core,minimum_clone_size+k]) for k in range(n+1)]
    for j in range(1,n+1):
        values = [
            determinant([[coeffs[k] if 0 <= (k := 2*col+1-row) <= n else 0
                          for col in range(j)] for row in range(j)])
            for coeffs in samples[:j+1]
        ]
        terms = forward_differences(values)
        if terms[0] <= 0 or any(term < 0 for term in terms[1:]):
            raise ArithmeticError(f"tail loses Hurwitz minor {j}")
    return sum(core)+minimum_clone_size


def main():
    tail = verify_tail()
    if sorted(WITNESSES) != list(range(9,tail)):
        raise ArithmeticError("a finite witness is missing")
    for order in sorted(WITNESSES):
        if len(WITNESSES[order]) != order:
            raise ValueError("incorrect witness order")
        certify_witness(WITNESSES[order])
    print("Certified a full-support counterexample at every integer order from 9 upward.")
    print(json.dumps({"interval": ["1", "1"]}))


if __name__ == '__main__':
    main()

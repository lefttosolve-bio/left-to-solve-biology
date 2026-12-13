"""One exact parameter square for stable noncliques at every CTLN order n≥9."""
from fractions import Fraction as F
from functools import lru_cache
from math import comb
import json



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


@lru_cache(None)
def basis(size):
    polys=[[F(1)]]
    for k in range(1,size):
        previous=polys[-1]
        p=[F(0)]*(k+1)
        for i,c in enumerate(previous):
            p[i]-=c*(k-1)/k
            p[i+1]+=c/k
        polys.append(p)
    return polys


def interpolate(values):
    v=[F(x) for x in values]
    coeff=[F(0)]*len(v)
    for factor,polynomial in zip(forward_differences(v),basis(len(v))):
        for i,c in enumerate(polynomial):
            coeff[i]+=factor*c
    out=[]
    for x in coeff:
        if x.denominator!=1:
            raise ArithmeticError("noninteger symbolic polynomial coefficient")
        out.append(x.numerator)
    return out


def principal_hurwitz(coefficients):
    h=len(coefficients)-1
    first=[[coefficients[k] if 0<=(k:=2*j+1-i)<=h else 0 for j in range(h)] for i in range(h)]
    matrix=[row[:] for row in first]
    minors=[]
    previous=1
    for i in range(h):
        pivot=matrix[i][i]
        if not pivot:
            return [determinant([row[:k] for row in first[:k]]) for k in range(1,h+1)]
        minors.append(pivot)
        for j in range(i+1,h):
            for k in range(i+1,h):
                x,rem=divmod(pivot*matrix[j][k]-matrix[j][i]*matrix[i][k],previous)
                if rem:
                    raise ArithmeticError("inexact Hurwitz determinant division")
                matrix[j][k]=x
            matrix[j][i]=0
        previous=pivot
    return minors


def value(p,x):
    y=F(0)
    for c in reversed(p):
        y=y*x+c
    return y


def compress(p):
    p=list(p)
    while len(p)>1 and p[-1]==0:
        p.pop()
    return p


@lru_cache(maxsize=512)
def monomial_to_bernstein(d,a,b):
    den=[comb(d,j) for j in range(d+1)]
    return tuple(tuple(sum(F(comb(k,j)*comb(i,j),den[j])*a**(i-j)*(b-a)**j
                           for j in range(min(k,i)+1)) for i in range(d+1)) for k in range(d+1))


def bernstein(p,a,b):
    matrix=monomial_to_bernstein(len(p)-1,a,b)
    return [sum(coef*c for coef,c in zip(row,p)) for row in matrix]


def positive_on(p,a,b,depth=0):
    p=compress(p)
    if value(p,a)<=0 or value(p,b)<=0:
        return False
    if min(bernstein(p,a,b))>0:
        return True
    if depth==10:
        return False
    middle=(a+b)/2
    return positive_on(p,a,middle,depth+1) and positive_on(p,middle,b,depth+1)


WITNESSES = {
    9: ([160, 24, 290, 128, 320, 130, 10, 272, 10], [1, 1, 1, 1, 1, 1, 1, 1, 1]),
    10: ([128, 24, 10, 128, 260, 130, 35, 272, 3, 160], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    11: ([130, 516, 320, 128, 41, 130, 514, 260, 514, 128, 64], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    12: ([130, 24, 10, 128, 260, 130, 128, 272, 10, 41, 2048, 128], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    13: ([130, 24, 10, 128, 260, 130, 0, 272, 10, 4137, 4, 128, 22], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    14: ([130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 4, 0, 22, 260], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    15: ([130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 4, 8192, 22, 128, 4], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    16: ([130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 4, 8192, 22, 128, 4, 66], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    17: ([130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 256, 66, 66], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    18: ([130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 10, 16384, 66, 4098], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    19: ([130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 256, 66, 66, 4098, 128], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    20: ([130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 66, 4098, 128, 66], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    21: ([130, 24, 10, 128, 260, 130, 8192, 272, 10, 4137, 65540, 128, 22, 1048704, 256, 10, 2050, 4098, 128, 262146, 130], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    22: ([130, 24, 10, 128, 260, 130, 8192, 272, 10, 4137, 65540, 128, 22, 1048704, 256, 10, 2050, 4098, 128, 262146, 130, 128], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    23: ([130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 4, 8192, 22, 128, 1048586, 81920, 66, 4098, 128, 10, 130, 128, 4098], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    24: ([130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    25: ([130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 1048704, 4, 66, 66, 4098, 128, 66, 130, 128, 4098, 128, 2], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    26: ([130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 2, 69634], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    27: ([130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 4, 8192, 22, 128, 1048586, 81920, 66, 4098, 128, 10, 130, 128, 4098, 128, 67108866, 20482, 128], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    28: ([130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 2, 69634, 4098, 2], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    29: ([130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 2, 69634, 4098, 268435458, 128], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    30: ([130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 268435458, 69634, 4098, 2, 128, 2], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    31: ([130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 268435458, 69634, 4098, 1073741826, 128, 1073741826, 128], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    32: ([130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 1073741826, 69634, 4098, 536870914, 1073741826, 128, 128, 2], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    33: ([130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 536870914, 69634, 4098, 1073741826, 1073741826, 128, 128, 4294967298, 1081360], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    34: ([130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 1073741826, 69634, 4098, 1073741826, 536870914, 128, 128, 4294967298, 268435504, 1049601], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    35: ([130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 268435458, 69634, 4098, 2, 128, 2], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 2, 1, 1, 1, 1, 1, 1, 5, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    36: ([130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 268435458, 69634, 4098, 2, 128, 2], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 3, 1, 1, 1, 1, 1, 1, 5, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    37: ([130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 268435458, 69634, 4098, 2, 128, 2], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 3, 1, 1, 1, 1, 1, 1, 6, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    38: ([130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 268435458, 69634, 4098, 2, 128, 2], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 3, 1, 1, 1, 1, 1, 1, 7, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    39: ([130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 268435458, 69634, 4098, 2, 128, 2], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 4, 1, 1, 1, 1, 1, 1, 7, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    40: ([130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 268435458, 69634, 4098, 2, 128, 2], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 4, 1, 1, 1, 1, 1, 1, 8, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    41: ([130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 268435458, 69634, 4098, 2, 128, 2], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 4, 1, 1, 1, 1, 1, 1, 9, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    42: ([130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 1073741826, 69634, 4098, 1073741826, 536870914, 128, 128, 4294967298, 268435504, 1049601], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 3, 1, 1, 1, 1, 1, 1, 7, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    43: ([130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 268435458, 69634, 4098, 2, 128, 2], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 5, 1, 1, 1, 1, 1, 1, 10, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    44: ([130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 268435458, 69634, 4098, 2, 128, 2], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 5, 1, 1, 1, 1, 1, 1, 11, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    45: ([130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 1073741826, 69634, 4098, 1073741826, 536870914, 128, 128, 4294967298, 268435504, 1049601], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 4, 1, 1, 1, 1, 1, 1, 9, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    46: ([130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 1073741826, 69634, 4098, 1073741826, 536870914, 128, 128, 4294967298, 268435504, 1049601], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 5, 1, 1, 1, 1, 1, 1, 9, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    47: ([130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 1073741826, 69634, 4098, 1073741826, 536870914, 128, 128, 4294967298, 268435504, 1049601], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 5, 1, 1, 1, 1, 1, 1, 10, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    48: ([130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 1073741826, 69634, 4098, 1073741826, 536870914, 128, 128, 4294967298, 268435504, 1049601], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 5, 1, 1, 1, 1, 1, 1, 11, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    49: ([130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 1073741826, 69634, 4098, 1073741826, 536870914, 128, 128, 4294967298, 268435504, 1049601], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 6, 1, 1, 1, 1, 1, 1, 11, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    50: ([130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 1073741826, 69634, 4098, 1073741826, 536870914, 128, 128, 4294967298, 268435504, 1049601], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 6, 1, 1, 1, 1, 1, 1, 12, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    51: ([130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 1073741826, 69634, 4098, 1073741826, 536870914, 128, 128, 4294967298, 268435504, 1049601], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 6, 1, 1, 1, 1, 1, 1, 13, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    52: ([130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 1073741826, 69634, 4098, 1073741826, 536870914, 128, 128, 4294967298, 268435504, 1049601], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 7, 1, 1, 1, 1, 1, 1, 13, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    53: ([130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 1073741826, 69634, 4098, 1073741826, 536870914, 128, 128, 4294967298, 268435504, 1049601], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 7, 1, 1, 1, 1, 1, 1, 14, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
}


def pencil(masks,sizes,s,t):
    n=len(masks)
    sparse=[[j for j in range(n) if mask>>j&1] for mask in masks]
    power=[[int(i==j) for j in range(n)] for i in range(n)]
    traces,coeffs=[],[1]
    for h in range(1,n+1):
        scaled=[[u*x for x in row] for u,row in zip(sizes,power)]
        shared=[s*sum(col) for col in zip(*scaled)] if s else [0]*n
        following=[]
        for active in sparse:
            row=shared[:]
            for j in active:
                row=[a+t*b for a,b in zip(row,scaled[j])]
            following.append(row)
        power=following
        traces.append(sum(power[i][i] for i in range(n)))
        new,r=divmod(sum((-1)**(k-1)*coeffs[h-k]*traces[k-1] for k in range(1,h+1)),h)
        if r:
            raise ArithmeticError("inexact Newton coefficient")
        coeffs.append(new)
    return coeffs


def translate(coefficients,q):
    n=len(coefficients)-1
    return [sum(coefficients[i]*comb(n-i,j-i)*q**(j-i) for i in range(j+1))
            for j in range(n+1)]


def equilibrium(masks,sizes,radius):
    n=len(masks)
    sources=[[j for j in range(n) if mask>>j&1] for mask in masks]
    denominator=pencil(masks,sizes,0,1)
    numerator=[[1]*n]
    for k in range(1,n):
        numerator.append([denominator[k]-sum(sizes[j]*numerator[-1][j] for j in row)
                          for row in sources])
    assert all(sum(sizes[j]*numerator[-1][j] for j in row)==denominator[n] for row in sources)
    sign=1 if value(denominator,F(3))>0 else -1
    return all(positive_on([sign*i for i in poly],3-radius,3+radius)
               for poly in [denominator,*map(list,zip(*numerator))])


def grid(masks,sizes,radius,keep_units=False):
    q,t=radius.denominator,3*radius.denominator+radius.numerator
    p0=pencil(masks,sizes,0,t)
    p1=[b-a for a,b in zip(p0,pencil(masks,sizes,1,t))]
    if not keep_units:
        d=max(k for k,x in enumerate(zip(p0,p1)) if any(x))
        p0,p1=p0[:d+1],p1[:d+1]
    offset=3*q
    rnum=radius.numerator
    lower=F(-rnum)
    upper=F(t)*(3+radius)/(3-radius)-offset
    a,b=translate(p0,q),translate(p1,q)
    trials=[principal_hurwitz([x+(offset+j)*y for x,y in zip(a,b)]) for j in range(len(a))]
    return trials,lower,upper


def finite_positive(masks,sizes,radius):
    if not equilibrium(masks,sizes,radius):
        return "normalized equilibrium"
    rows,lo,hi=grid(masks,sizes,radius)
    for h,column in enumerate(zip(*rows),1):
        poly=interpolate(list(column[:h+1]))
        if any(value(poly,F(j))!=column[j] for j in range(h+1,len(column))):
            raise ArithmeticError("incorrect degree bound in s")
        if not positive_on(poly,lo,hi):
            return f"Hurwitz minor {h}"
    return None


def tail_positive(masks,base,radius,first):
    n=len(masks)
    assert all(not mask>>(n-1)&1 for mask in masks)
    if not equilibrium(masks,[*base,first],radius):
        return "infinite normalized equilibrium"
    stores=[grid(masks,[*base,k],radius,True) for k in range(first,first+n+1)]
    lo,hi=stores[0][1:]
    for h in range(1,n+1):
        coefficients=[forward_differences([block[0][j][h-1] for block in stores]) for j in range(n+1)]
        if any(any(row[h+1:]) for row in coefficients):
            raise ArithmeticError("incorrect degree bound in the class size")
        for f in range(h+1):
            seq=[row[f] for row in coefficients]
            if not any(seq) and f>0:
                continue
            poly=interpolate(seq[:h+1])
            if any(value(poly,F(j))!=seq[j] for j in range(h+1,len(seq))):
                raise ArithmeticError("incorrect bilinear degree bound")
            if not positive_on(poly,lo,hi):
                return f"Hurwitz {h}, Newton degree {f}"
    return None





def main():
    radius=F(173,20000)
    if (3-radius)*(1-radius)<=1:
        raise ArithmeticError("square leaves the legal parameter domain")
    if set(WITNESSES)!=set(range(9,54)):
        raise ArithmeticError("finite quotient coverage is incomplete")
    for n,(masks,sizes) in sorted(WITNESSES.items()):
        if sum(sizes)!=n or min(sizes)<=0 or not any(masks):
            raise ArithmeticError(f"invalid quotient witness at order {n}")
        why=finite_positive(masks,sizes,radius)
        if why:
            raise ArithmeticError(f"order {n}: {why}")
    motif=[24,4,1,32,34,3,1]
    sizes=[1,1,1,3,4,1]
    first=54-sum(sizes)
    why=tail_positive(motif,sizes,radius,first)
    if why is not None:
        raise ArithmeticError(why)
    print("Every CTLN order n>=9 has a stable positive nonclique throughout |s-3|, |t-3| <= 173/20000.")
    print(json.dumps({"interval": ["1","1"]}))


if __name__=="__main__":
    main()

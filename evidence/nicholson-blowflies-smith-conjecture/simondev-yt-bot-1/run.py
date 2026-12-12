"""An explicit Nicholson Smith-gap certificate near c=1, using rationals only."""
from fractions import Fraction as Q
from math import factorial, isqrt
import json


def check(test):
    if not test:
        raise ArithmeticError("certificate failed")


def atan_sum(x, n):
    return sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(n))


# Lower pi bound by Machin's identity, rounded down to 80 places.
D = 10**80
lower = 16*atan_sum(Q(1,5),64)-4*atan_sum(Q(1,239),21)
p = Q((D*lower)//1, D)
check(3 < p < 4)
L = Q(isqrt((p*D).numerator**2 // (2*(p*D).denominator**2)), D)
check(2 < L and 2*L*L < p*p)

# For 1<c<=1.022 the entire eventual interval lies above 1.
# exp(1.022) < 2.8 follows from a geometric remainder majorant.
s = Q("1.022")
check(sum(s**j/factorial(j) for j in range(11))
      + s**11/factorial(11)/(1-s/12) < Q("2.8"))
# (1+e^2)^2 - (1-e)^2 = 2e+e^2+e^4.
# Bound the reduced coefficient after dividing by e, to give
# outer^2-1 <= 2e(1+3e), outer=(1+e^2)/(1-e).
# The slack after dividing once more by e is 1-10e+5e^2.
check(1-10*(s-1) > 0)
# (1+3e)*((1-2e)^2+e/2) = 1 + e*(-1/2-13e/2+12e^2).
check(12*(s-1)**2 < Q(1,2))

# The active rectangle range stops strictly before c-1 = 10^-22.
# Group the square roots of c-1 by octaves. Endpoints and delay caps
# are given by these formulas for the whole finite list.
N = 256
T = Q(1000)
area = Q(0)
count = 0
last = None
for j in reversed(range(32)):
    for i in range(N, 2*N):
        da = Q(i, 2*N*2**j*(10**11+1))
        db = Q(i+1, 2*N*2**j*(10**11+1))
        c0, c1 = 1+da**2, 1+db**2
        H = Q((D*L*(1-2*db**2)/db)//1,D)-1
        check(1 < c0 < c1 < 1+Q(1,10**22) < s and T < H)
        check(last is None or last == c0)
        last = c1
        # log(1+v)>=v/(1+v) and exp(-T)<2^(-1000).
        check(2**1000*(c0-1) > c0*c0+c0)
        k = 1/(2-c1)
        outer = (1+db**4)*k
        check(1 < c1 < k < outer)
        check((outer**2-1)*((H+1)**2+p*p/4) < p*p)
        area += (c1-c0)*(H-T)
        count += 1

print("Verified",count,"positive-area gap rectangles")
print("Each row is [1+da^2, 1+db^2] x [1000, floor(D*L*(1-2*db^2)/db)/D-1]")
print("Strict circle margin per row: (1/k-1/outer)/2")
print("Total area:",area)
print(json.dumps({"interval":[str(area),str(area)]}))

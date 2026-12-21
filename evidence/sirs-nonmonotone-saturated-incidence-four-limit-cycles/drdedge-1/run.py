"""Exact local focus and global comparison identities for the SIRS model.

All interpolation is over the rationals. See README.md for degree bounds,
signs, admissibility, and the analytical interpretation of the checks.
"""
from fractions import Fraction as F
from itertools import product
import json


def require(test):
    if not test:
        raise ArithmeticError("SIRS certificate failed")


def odd(n, L, B, C, c, h):
    """[z^n] R(x(z)) by Lagrange inversion, through exact degree n."""
    # q = Q, r = (c+h*x)/Q, w = Q/(1+x), g = G/x^2
    q = [F(1), L, B, C]
    r, w, g = [], [], []
    for j in range(n + 1):
        num = c if j == 0 else h if j == 1 else F(0)
        r.append(num - sum(q[i]*r[j-i] for i in range(1, min(j, 3)+1)))
        w.append((q[j] if j < 4 else F(0)) - (w[j-1] if j else F(0)))
        g.append(F(2, j+2)*w[j])
    # y = g^(-n/2) satisfies g y' = (-n/2) g' y.
    y = [F(1)]
    for j in range(1, n):
        y.append(sum(((1-F(n, 2))*i-j)*g[i]*y[j-i]
                     for i in range(1, j+1))/j)
    return sum(i*r[i]*y[n-i] for i in range(1, n+1))/n


def check_local():
    for L, c, h in product(map(F, range(2)), repeat=3):
        require(odd(1, L, 0, 0, c, h) == h-c*L)
    # On F=0 normalize c to one. Interpolate in L,B,C.
    for L, B, C in product(map(F, range(4)), repeat=3):
        require(odd(3, L, B, C, 1, L) == (B*(5*L-2)-3*C)/3)
    # Substitute H=0. Interpolate in L,B.
    for L, B in product(map(F, range(6)), repeat=2):
        C = B*(5*L-2)/3
        require(odd(5, L, B, C, 1, L) ==
                -2*B*(L-1)*(35*L*(L-1)+6)/45)


def check_comparison():
    # Denominators are cleared. The identity has degree at most (3,1,3).
    for a, D, x in product(map(F, range(4)), map(F, range(2)), map(F, range(4))):
        D0 = (5*a+2)/3
        # Numerator of Z' for Z = x^2 (1-D*x)/(1-a*x).
        numerator = (2*x-3*D*x*x)*(1-a*x) + a*x*x*(1-D*x)
        q = 2-(3*D+a)*x+2*a*D*x*x
        require(numerator == x*q)
        # 1 - (1+x)q/(2(1-ax)^3) = Z*J(x).
        remainder = (F(2, 3)*x*x*(1+a)*(4*a+3-(3*a*a+2*a)*x)
                     + x*(D-D0)*(3-2*a*x)*(1+x))
        require(2*(1-a*x)**3-(1+x)*q == remainder)
        require(3*(D0*(4*a+3)-(3*a*a+2*a)) == 11*a*a+17*a+6)


def check_witness():
    # Start from the original parameters and the equilibrium, without
    # assuming the trace or any focus value.
    b, d, mu, delta = F(12218,3211), F(41,741), F(700,741), F(8,247)
    k, alpha, beta = F(247,15606), F(5,1734), F(-262,2601)
    S, I, R = F(57), F(1), F(140,13)
    p = d+delta
    D = 1+beta+alpha
    require(min(b,d,mu,delta,k,alpha,4*alpha-beta*beta,S,I,R) > 0)
    require(d+mu == 1 and b == d*(S+I+R) and k*S == D and p*R == mu*I)
    K, A, r = k/D, alpha/D, -(beta+2*alpha)/D
    T = K*mu-p*p
    require(r == K+p and T > 0)
    u = p*A/T
    c, h = 2*A-p*(1+r), A*(2+p)
    L, B, C = u-r, A-u*r, u*A
    require(0 < u < r < 1 and B < 0)
    require(odd(1,L,B,C,c,h) == odd(3,L,B,C,c,h) == 0)
    require(odd(5,L,B,C,c,h) > 0)
    # Triangular Jacobian in p,A at fixed r,u on Hopf.
    require((A+(1+r)*L)*(5*L-2-3*u) != 0)
    return 3


if __name__ == "__main__":
    check_local()
    check_comparison()
    attained = check_witness()
    print(json.dumps({"interval": [str(attained), "3"]}))

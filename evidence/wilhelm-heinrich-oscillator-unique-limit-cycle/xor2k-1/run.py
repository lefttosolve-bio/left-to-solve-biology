"""Exact rational bounds for the near-Hopf uniqueness certificate in README.md."""
from fractions import Fraction as F
from math import isqrt
import json


def require(condition):
    if not condition:
        raise ArithmeticError("certificate inequality failed")


def up(x):
    """Round up on a rational grid to keep denominators small."""
    scale = 10**15
    return F(-((-x * scale) // 1), scale)


def root(x):
    scale = 10**15
    return F(isqrt((x * scale**2) // 1) + 1, scale)


def exp_bound(x):
    require(0 <= x < 1)
    return up(1 / (1 - x))


H = F(7, 100)


def certify(l, h):
    # l <= t = 1/a <= h. All variables used as divisors are positive.
    require(0 <= l < h <= F(1, 2))
    eta = H**2 * h**5
    k = 1 + eta
    W = 1 + (1 + h**2) / 100
    S = up(W / (2 - h))
    # Global part under the contrary Floquet inequality.
    j = root(h)
    L = up((1+h**2)*H*root(S) + 3*S*H**2*h**4*j + (W+1)*H**2*h**3*j)
    # Smooth the indicator of the negative arc with a triangular kernel.
    beta = F(5, 4)
    loss = up(beta*(eta + 2*H*root(S)*h*j*(9*h**2+4*h+1)
                    + 6*S*eta*h + 2*(W+1)*eta))
    require(loss < 1)
    T = up((F(44, 7)+2*beta*k)/(1-loss))
    m = up(T*L*j/2)
    angle = up(beta*(eta + k*exp_bound(m)*m/2))
    for refinement in range(3):
        require(angle < 1)
        w = 1-angle  # lower bound for omega
        D = 4*w**2-1
        require(D-eta > k)
        # Bound R/t^(3/2) using the first harmonic twice.
        top = 1+angle
        trans = up(root((1+(top**2-1)*h**2)**2 + 4*top**2*h**2))
        r = up((root(2*S)*H*trans + (2*W+3*top*h*S)*H**2*h**3*j)/w**2)
        R = r*h*j
        invsum = up(1 + F(9, 2)/(D-eta))
        A = up(R + invsum*k*exp_bound(m)*m**2/2)
        for _ in range(5):
            A = min(A, up(R + exp_bound(A)*A**2/2))
        e = exp_bound(A)
        alpha = up(e*A/2)
        require(alpha < 1)
        J = up(1/(1-alpha))
        V = up(e*J**2/2)
        # |omega-1| <= |omega^2-1| from the oscillator equation.
        if refinement < 2:
            angle = min(angle, up(eta + k*V*R))
    B = up(F(1, 4)+k/(4*(D-eta)))
    C = up((J+1)*V/2 + e*J**3/6)
    G = up(C + V**2/2 + V*(J**2+J+1)/6 + e*J**4/24)
    E = up(G + C*(V+B)/2 + C/2 + V**2/2 + V**3*R/6
           + V*J**3/6 + e*J**5/120)
    # First harmonic and upper bound for eta / (t R)^2.
    N = up(F(1,8) + k/(8*(D-eta)) + E*R**2)
    f = up(H**2*h**3 + k*N*r**2*h)  # |omega^2-1| / t^2
    s = 1 + f*h**2
    den = 1 + 4*(1-f*h**2)*l**2
    require(1-f*h**2 > 0)
    U = up(k*((f/D+s)/(2*den) + E*r**2*(h+1/w)))
    # First harmonic of the Riccati equation. A strict gap is impossible
    # for any cycle satisfying the contrary Floquet inequality.
    transfer2 = (1 + f*h**4)**2 + 4*s*h**2
    right = up(root(2*S*U*transfer2) + (2*W+3*root(s)*h*S)*U*h**2*R)
    left = 1-N*R**2
    require(left - right > F(7,100))
    return left-right


def check_box():
    # kappa1 in [3+4p,3+5p], kappa3,4,5 in [1,1+p], kappa2 in [1,2].
    p = F(6, 100000)
    require(3+4*p-3*(1+p) > 0)
    require(5*p/2 <= H**2/(2*(1+p))**5)


def main():
    check_box()
    for i in range(64):
        certify(F(i,128), F(i+1,128))
    print(json.dumps({"interval": ["1", "1"]}))


if __name__ == "__main__":
    main()

"""Uniform uniqueness for 0 < (k/S - 1)/(bc) <= 1/100, b+c=1.

All bounds apply to an arbitrary cycle with a noncontracting multiplier.
See README.md for the identities giving the recurrence and contradiction.
"""
import json
from fractions import Fraction as F
from math import isqrt


SCALE = 10**12
LIMIT = F(1, 100)
HALF = F(1, 2)
THREE_HALVES = F(3, 2)


def up(x):
    """Round toward +infinity to keep numerators small."""
    return F(-((-x * SCALE) // 1), SCALE)


def root(x):
    """Rational strict upper bound on the nonnegative square root."""
    return F(isqrt((x * SCALE**2) // 1) + 1, SCALE)


def certify(lo, w):
    # lo <= omega <= w. All names below are upper bounds except K, Hmin.
    p = w*w
    Hmin, H = 1 + 4*lo*lo, 1 + 4*p
    delta = p*LIMIT
    m = 1 + delta
    J2 = up(p*delta + m*m*(m+1))
    B = up(4*m*(p + m*(m+1)))
    K = THREE_HALVES
    f = None

    for _ in range(16):
        # (1) Test the equation for r against v'. Solve L^2 <= l L + B.
        l = root((H + 2*J2)/K)
        L = up((l + root(l*l + 4*B))/2)
        a = up(root(LIMIT)*L)

        # (2) Winding and a periodic derivative estimate.
        speed = 1 - w*LIMIT - F(13, 10)*a
        if speed <= 0 or 3*K <= 4:
            raise ArithmeticError("period or dissipation estimate failed")
        theta = up(F(44, 7)/speed)
        C = up(theta * root(F(1, 12)))
        x = up(a * root(1 + J2))
        K = max(K, 2 - up(C*w*x/(3*K-4)))

        # (3) Bound the residual and the variation of harmonic energy.
        d = up(C*a)
        g = up(delta + d*root(1 + J2))
        f = g if f is None else min(f, g)
        Q = up(2 + theta*f)
        e = up(root(Q)*a)
        d = min(d, e)
        J2 = min(J2, up(p*(delta + d*root(1 + J2))**2))
        gap = 1 - w*d
        if gap <= 0:
            raise ArithmeticError("residual bound requires positive damping")
        P = min(Q, up(2 + HALF*theta*f*root(Q-1)))
        V = up((3*P + f*Q)/4)
        P = min(P, up(2 + HALF*theta*f*root(V-1)))
        U = up(P + f*root(Q*V))
        f = min(f, up((HALF*root(U)*a + delta)/gap))
        h = up(d + d*(e + delta)/gap)
        B = min(B, up(p*(e + THREE_HALVES*w*h/K)))

    # (4) Energy variance and the quadratic approximation for R.
    error = w*root(V-1)*(2*root(Q/Hmin)*L*f + root(LIMIT))
    bound = up(L*(L*U/(2*Hmin) + error))
    if bound >= 1:
        raise ArithmeticError(f"no contradiction on [{lo}, {w}]: {bound}")
    return bound


def main():
    n = 32
    worst = max(certify(F(i, 2*n), F(i+1, 2*n)) for i in range(n))
    print(f"{n} closed omega intervals, maximum contradiction bound {worst}")
    print(json.dumps({"interval": ["1", "1"]}))


if __name__ == "__main__":
    main()

# SPDX-License-Identifier: Apache-2.0
"""Gaussian adjacent NK model (K=1): the two leading modes and finite rings."""
import json
from fractions import Fraction as F
from math import factorial, isqrt


def require(test):
    if not test:
        raise ArithmeticError("certificate failed")


def atan_bounds(n, terms):
    require(n > 1 and terms > 0 and terms % 2 == 0)
    lo = sum(F((-1)**k, (2*k+1)*n**(2*k+1)) for k in range(terms))
    return lo, lo + F(1, (2*terms+1)*n**(2*terms+1))


def gaussian_factor(scale):
    # Machin's identity, followed by an integer bracket on 1/sqrt(2*pi).
    a, b = atan_bounds(5, 110)
    c, d = atan_bounds(239, 36)
    lo, hi = 16*a - 4*d, 16*b - 4*c
    require(3 < lo < hi < 4)
    z = isqrt(scale**2 // (2*hi))
    require(z > 0 and 2*hi*z*z <= scale**2 < 2*lo*(z+1)**2)
    return z


def enclose(n, negative, steps, barrier):
    # Signed, unnormalized probabilists' Hermite basis. The Gram diagonal is i!.
    S = 10**135
    z = gaussian_factor(S)
    f = [factorial(i) for i in range(n)]
    h = [0]*(2*n)
    h[1] = 1 << (2*n-1)
    for j in range(3, 2*n, 2):
        h[j], rem = divmod(h[j-2]*(j-2), 4)
        require(rem == 0)
    scale = S << (2*n)

    def coupling(x):
        return [sum(h[i+j]*x[j] for j in range(1-i%2, n, 2)) for i in range(n)]

    def image(x, a, factor):
        y = [factor*t for t in a]
        y[0] += x[0]*(scale//2)
        return y

    # Only propose an integer polynomial. No convergence assumption is used.
    def step(x):
        y = image(x, coupling(x), z)
        return [t//(scale*d) for t, d in zip(y, f)]

    unit = 10**80 * isqrt(f[-1])
    x = [unit] + [0]*(n-1)
    for _ in range(steps):
        y = step(x)
        if negative:
            # The filter T(7T-4I) suppresses the positive leading eigenvalue.
            y = step([7*t-4*u for t, u in zip(y, x)])
        x = [unit*t//y[0] for t in y]

    # The certificate starts here, for the resulting exact integer vector.
    norm2 = sum(d*t*t for d, t in zip(f, x))
    require(norm2 > 0)
    a = coupling(x)

    def moments(factor):
        y = image(x, a, factor)
        r = F(sum(t*u for t, u in zip(x, y)), scale*norm2)
        v = sum(F(t*t, d) for t, d in zip(y, f))/(scale**2*norm2)
        return (-r if negative else r), v

    r0, v0 = moments(z)
    r1, v1 = moments(z+1)
    low, high = min(r0, r1), max(r0, r1)
    require(low > barrier)
    # Affinity for the Rayleigh quotient, convexity for the squared norm.
    # Sum over all omitted output rows of the squared orthonormal entries.
    variance = max(v0, v1) + F(2, 3**n) - low**2
    require(variance >= 0)
    return low, high + variance/(low-barrier)


def outward(a, b, places):
    scale = 10**places

    def decimal(k):
        return f"{k//scale}.{k%scale:0{places}d}"

    return [decimal(a*scale//1), decimal(-((-b)*scale//1))]


def main():
    # The HS norm squared is 1/3. Rayleigh bounds certify the barriers used
    # in the residual estimates. Both are checked before reporting results.
    hs2 = F(1, 3)
    barrier = F(1, 10)
    L, U = enclose(256, False, 85, barrier)
    require(hs2 - L*L < barrier**2)
    second_barrier = F(1, 50)
    B, C = enclose(256, True, 105, second_barrier)
    left = hs2 - L*L - B*B
    require(0 < left < second_barrier**2)
    require(hs2 - L*L < (F(153, 1000)*L)**2)
    require(left < (F(32, 1000)*L)**2 < B*B)

    interval = outward(L, U, 120)
    beta = outward(B, C, 120)
    require(F(interval[1]) - F(interval[0]) == F(1, 10**120))
    require(F(beta[1]) - F(beta[0]) <= F(2, 10**120))
    print("magnitude of the negative eigenvalue:", beta)

    L, U = map(F, interval)
    B, C = map(F, beta)
    # The omitted terms after the first pair have nonnegative sum
    # (interlacing) and absolute sum at most (0.032 lambda)^N.
    for n in (3, 4, 10, 100):
        a, b = (B, C) if n % 2 == 0 else (-C, -B)
        lo = (2*L)**n + (2*a)**n
        hi = (2*U)**n + (2*b)**n + (F(64, 1000)*U)**n
        print("N =", n, "leading:", outward((2*L)**n, (2*U)**n, 10),
              "expected peaks:", outward(lo, hi, 10))
    print(json.dumps({"interval": interval}))


if __name__ == "__main__":
    main()

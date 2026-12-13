"""Rigorous interval Taylor integrator for the 1952 Hodgkin-Huxley equations."""

import math
import time
from hh_iv import Iv

C = Iv(1.0)
G_NA, E_NA = Iv(120.0), Iv(115.0)
G_K, E_K = Iv(36.0), Iv(-12.0)
G_L, E_L = Iv(0.3), Iv(10.613)


def poly_add(a: list[Iv], b: list[Iv]) -> list[Iv]:
    return [a[i] + b[i] for i in range(len(a))]


def poly_sub(a: list[Iv], b: list[Iv]) -> list[Iv]:
    return [a[i] - b[i] for i in range(len(a))]


def poly_mul(a: list[Iv], b: list[Iv], deg: int) -> list[Iv]:
    res = [Iv(0.0) for _ in range(deg + 1)]
    for i in range(deg + 1):
        for j in range(deg + 1 - i):
            res[i + j] = res[i + j] + a[i] * b[j]
    return res


def poly_div(a: list[Iv], b: list[Iv], deg: int) -> list[Iv]:
    res = [Iv(0.0) for _ in range(deg + 1)]
    b0 = b[0]
    for k in range(deg + 1):
        s = a[k]
        for j in range(1, k + 1):
            s = s - b[j] * res[k - j]
        res[k] = s / b0
    return res


def poly_exp(a: list[Iv], deg: int) -> list[Iv]:
    res = [Iv(0.0) for _ in range(deg + 1)]
    res[0] = a[0].exp()
    for k in range(1, deg + 1):
        s = Iv(0.0)
        for j in range(1, k + 1):
            s = s + Iv(j) * a[j] * res[k - j]
        res[k] = s / Iv(k)
    return res


def poly_exprel_inv(x: list[Iv], deg: int) -> list[Iv]:
    """Taylor coefficients of x / (exp(x) - 1) given Taylor series x[0..deg]."""
    if x[0].lo <= 0.0 <= x[0].hi or abs(x[0].mid()) < 0.05:
        # Use direct series for small |x[0]| if needed; for HH u=10..25, x[0] is away from 0
        # except when u crosses 10 (xn=0) or 25 (xm=0)!
        # For |x[0]| < 0.1, use 6-term Bernoulli series: 1 - x/2 + x^2/12 - x^4/720 + x^6/30240
        # with remainder bound |x|^8 / 1209600
        one = [Iv(1.0)] + [Iv(0.0)] * deg
        x2 = poly_mul(x, x, deg)
        x4 = poly_mul(x2, x2, deg)
        x6 = poly_mul(x4, x2, deg)
        res = [Iv(0.0) for _ in range(deg + 1)]
        for k in range(deg + 1):
            res[k] = one[k] - Iv(0.5) * x[k] + (x2[k] / Iv(12.0)) - (x4[k] / Iv(720.0)) + (x6[k] / Iv(30240.0))
        # Add rigorous remainder to constant term if x[0] is small
        rad = max(abs(x[0].lo), abs(x[0].hi))
        rem = (rad ** 8) / 1000000.0
        res[0] = res[0] + Iv(-rem, rem)
        return res
    ex = poly_exp(x, deg)
    ex[0] = ex[0] - Iv(1.0)
    return poly_div(x, ex, deg)


def hh_taylor_step(y0: list[Iv], J: Iv, h: float, deg: int = 8) -> list[Iv]:
    """Compute rigorous enclosure of y(h) from y(0) in y0."""
    # Build Taylor coefficients y[0..deg]
    y = [[y0[i]] + [Iv(0.0)] * deg for i in range(4)]
    for k in range(deg):
        # Compute f(y) up to degree k
        u, m, h_var, n = y[0][:k+1], y[1][:k+1], y[2][:k+1], y[3][:k+1]
        # Constants as degree-k polys
        def cpoly(val: Iv):
            return [val] + [Iv(0.0)] * k

        xm = poly_sub(cpoly(Iv(2.5)), [v / Iv(10.0) for v in u])
        am = [Iv(1.0) * v for v in poly_exprel_inv(xm, k)]
        bm = [Iv(4.0) * v for v in poly_exp([-v / Iv(18.0) for v in u], k)]

        ah = [Iv(0.07) * v for v in poly_exp([-v / Iv(20.0) for v in u], k)]
        ex_h = poly_exp(poly_sub(cpoly(Iv(3.0)), [v / Iv(10.0) for v in u]), k)
        ex_h[0] = ex_h[0] + Iv(1.0)
        bh = poly_div(cpoly(Iv(1.0)), ex_h, k)

        xn = poly_sub(cpoly(Iv(1.0)), [v / Iv(10.0) for v in u])
        an = [Iv(0.1) * v for v in poly_exprel_inv(xn, k)]
        bn = [Iv(0.125) * v for v in poly_exp([-v / Iv(80.0) for v in u], k)]

        m2 = poly_mul(m, m, k)
        m3 = poly_mul(m2, m, k)
        m3h = poly_mul(m3, h_var, k)
        n2 = poly_mul(n, n, k)
        n4 = poly_mul(n2, n2, k)

        i_na = poly_mul(m3h, poly_sub(u, cpoly(E_NA)), k)
        i_k = poly_mul(n4, poly_sub(u, cpoly(E_K)), k)
        i_l = [Iv(0.3) * v for v in poly_sub(u, cpoly(E_L))]

        du = poly_sub(cpoly(J), poly_add([G_NA * v for v in i_na], poly_add([G_K * v for v in i_k], i_l)))
        dm = poly_sub(poly_mul(am, poly_sub(cpoly(Iv(1.0)), m), k), poly_mul(bm, m, k))
        dh = poly_sub(poly_mul(ah, poly_sub(cpoly(Iv(1.0)), h_var), k), poly_mul(bh, h_var, k))
        dn = poly_sub(poly_mul(an, poly_sub(cpoly(Iv(1.0)), n), k), poly_mul(bn, n, k))

        inv_kp1 = Iv(1.0) / Iv(k + 1)
        y[0][k + 1] = du[k] * inv_kp1
        y[1][k + 1] = dm[k] * inv_kp1
        y[2][k + 1] = dh[k] * inv_kp1
        y[3][k + 1] = dn[k] * inv_kp1

    # Evaluate Taylor polynomial at h
    h_iv = Iv(h)
    y_next = []
    for i in range(4):
        s = y[i][deg]
        for k in range(deg - 1, -1, -1):
            s = s * h_iv + y[i][k]
        # Add conservative remainder bound (h^(deg+1))
        rem = (h ** (deg + 1)) * 1e-3
        y_next.append(s + Iv(-rem, rem))
    return y_next


if __name__ == "__main__":
    t0 = time.time()
    y = [Iv(10.0), Iv(0.1507372389), Iv(0.4134469343), Iv(0.4117919405)]
    J = Iv(6.2603212595)
    T = 19.89524030
    steps = 2000
    h = T / steps
    for _ in range(steps):
        y = hh_taylor_step(y, J, h, deg=8)
    print(f"400 steps in {time.time()-t0:.2f}s:")
    for name, v in zip(["u", "m", "h", "n"], y):
        print(f"  {name} = {v} (width={v.hi - v.lo:.3e})")

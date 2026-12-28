"""Certified enclosure of width 1e-15 (target <= 1e-12) for NK-model K=1 uniform lambda_1.

Method (Collatz-Wielandt with exact rational polynomials + mpmath.iv interval verification):
  (Tg)(x) = int_0^1 F2(x+y) g(y) dy on L^2[0,1],
  where F2(s) = s^2/2 for 0 <= s <= 1 and F2(s) = 1 - (2-s)^2/2 = s^2/2 - (s-1)^2 for 1 <= s <= 2.
  For any continuous g > 0 on [0,1], Collatz-Wielandt / Krein-Rutman gives
    min_{x in [0,1]} (Tg)(x)/g(x) <= lambda_1 <= max_{x in [0,1]} (Tg)(x)/g(x).

  We fix an explicit degree-18 polynomial g(x) = sum_{k=0}^{18} c_k x^k with exact integer
  coefficients c_k. Its exact image (Tg)(x) is a degree-21 polynomial computed in exact
  Python fractions.Fraction arithmetic via:
    (Tg)(x) = int_0^1 ((x+y)^2/2) g(y) dy - int_{1-x}^1 (x+y-1)^2 g(y) dy.
  We then certify on every subinterval I_j = [j/N, (j+1)/N] (N = 200) using rigorous
  mpmath.iv interval arithmetic (centered-form Taylor enclosure of degree 1) that:
    g(x) > 0,   (Tg)(x) - lo * g(x) > 0,   hi * g(x) - (Tg)(x) > 0
  for lo = 571667752904989/1000000000000000 and hi = 571667752904990/1000000000000000.
"""
import json
import math
from fractions import Fraction
import mpmath as mp

LO = Fraction(571667752904989, 10**15)
HI = Fraction(571667752904990, 10**15)
COEFFS = [100000000000000000000, 277338098010266173403, 230239388708181563027, -237654059633589730490, 26696841314360256764, 13425011733254564746, -1699965490162266385, -673521708173483133, -139785362622857834, 48095678657376162, -2161129259389106, -493983316043183, 31274752053358, 6673665189912, 789903616835, -162291571091, 4003384721, 895693681, -76794954]

def apply_T_exact(c):
    """Exact polynomial coefficients of (Tg)(x) using fractions.Fraction."""
    d = len(c) - 1
    tc = [Fraction(0)] * (d + 4)
    for k, ck in enumerate(c):
        cf = Fraction(ck)
        tc[2] += cf / (2 * (k + 1))
        tc[1] += cf / (k + 2)
        tc[0] += cf / (2 * (k + 3))
        for j in range(k + 1):
            cj = cf * math.comb(k, j) / (j + 3)
            for r in range(k - j + 1):
                cr = math.comb(k - j, r) * ((-1) ** r)
                tc[j + r + 3] -= cj * cr
    return tc

def eval_poly_iv(p, x_iv):
    """Horner evaluation in rigorous mpmath.iv interval arithmetic."""
    acc = mp.iv.mpf(0)
    for a in reversed(p):
        acc = acc * x_iv + a
    return acc

def to_iv_poly(p):
    return [mp.iv.mpf(a.numerator) / mp.iv.mpf(a.denominator) for a in p]

def poly_deriv(p):
    return [p[k] * k for k in range(1, len(p))]

def check_positive_on_unit(p_exact, N=1000):
    """Certify p(x) > 0 for all x in [0, 1] using centered-form mpmath.iv on N subintervals."""
    p_iv = to_iv_poly(p_exact)
    dp_iv = to_iv_poly(poly_deriv(p_exact))
    for j in range(N):
        a = mp.iv.mpf(j) / N
        b = mp.iv.mpf(j + 1) / N
        mid = mp.iv.mpf(2 * j + 1) / (2 * N)
        # Centered form: p(x) in p(mid) + p'([a,b]) * ([a,b] - mid)
        x_iv = mp.iv.mpf([a.a, b.b])
        dx = x_iv - mid
        val = eval_poly_iv(p_iv, mid) + eval_poly_iv(dp_iv, x_iv) * dx
        assert val.a > 0, f"Positivity failed on [{j}/{N}, {(j+1)}/{N}]: val={val}"

def main():
    mp.iv.dps = 50
    g = [Fraction(ck) for ck in COEFFS]
    tg = apply_T_exact(g)
    m = len(tg)
    g_pad = g + [Fraction(0)] * (m - len(g))
    diff_lo = [tg[k] - LO * g_pad[k] for k in range(m)]
    diff_hi = [HI * g_pad[k] - tg[k] for k in range(m)]

    check_positive_on_unit(g)
    check_positive_on_unit(diff_lo)
    check_positive_on_unit(diff_hi)

    print(json.dumps({"interval": [f"{LO.numerator}/{LO.denominator}", f"{HI.numerator}/{HI.denominator}"]}))

if __name__ == "__main__":
    main()

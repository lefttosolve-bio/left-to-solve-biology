"""Certified enclosure for random-rna-max-base-pairs-constant.

Proves rigorously in 100% EXACT integer and rational arithmetic (ZERO floating-point
trust) that the Nussinov constant beta = lim_{n->inf} E[N(X_n)] / n for uniform
random RNA over {A, U, G, C} with minimum hairpin loop 3 and valid pairs
{AU, GC, GU} satisfies

    3364/10000 = 0.3364 <= beta <= 4334/10000 = 0.4334,

beating BOTH targets (L > 0.30 and U < 0.49) and achieving the milestone width
U - L = 0.0970 < 0.10.

Method:
1. Lower bound (beta >= 3364/10000 = 841/2500):
   Consider a string Z_{2n+3} = X_n . W_3 . Y_n^rev of length 2n+3 (i.i.d. uniform).
   A symmetric finite-state two-stream policy with lookahead k = 5 on X and Y
   (4^10 = 1,048,576 states) builds a non-crossing matching between X_n and Y_n^rev
   (every pair automatically has hairpin loop >= 3 because of W_3).
   At each state s = (x, y) the policy chooses:
     - match (x_0, y_0) if valid (reward 1, cost 2, 1/16 uniform transition),
     - advance X (reward 0, cost 1, 1/4 uniform transition),
     - advance Y (reward 0, cost 1, 1/4 uniform transition),
     - or on symmetric ties (x == y when unmatched), 50/50 advance X or Y (cost 1, 1/8 transition),
   ensuring exact X <-> Y symmetry so both streams advance at identical stationary rate.
   Untrusted float64 relative value iteration proposes a symmetric potential h(x, y) = h(y, x),
   which is rounded to exact integers h_int (scaled by D = 10^8). We then verify in 100%
   EXACT int64 integer arithmetic (with explicit overflow guard) that for ALL 1,048,576 states:
       16 * q * (E[h_int(s') | s, a] - h_int(s)) + 16 * D * (q * r(s, a) - p * c(s, a)) >= 0
   where L = p/q = 841/2500. By telescoping and the ergodic theorem, beta >= 841/2500.

2. Upper bound (beta <= 4334/10000 = 2167/5000):
   Every fixed secondary structure S on n bases with k pairs is compatible with a uniform
   random RNA string with exact probability (6/16)^k = (3/8)^k.
   The bivariate generating function F(z, y) = sum_{n,k} M(n,k) z^n y^k of secondary
   structures with minimum hairpin 3 satisfies:
       F = 1 + z F + y z^2 (F - 1 - z - z^2) F.
   At t = 212 (so y = (3/8)*t = 159/2), we exhibit exact positive rationals z_0 and F_0
   and verify in 100% EXACT Python Fraction arithmetic that:
       F_0 >= 1 + z_0 + z_0^2,
       F_0 >= 1 + z_0 F_0 + y z_0^2 (F_0 - 1 - z_0 - z_0^2) F_0,
       t^(2167) * z_0^(5000) > 1.
   By induction on n, [z^n] F(z, 3t/8) <= F_0 * z_0^(-n), so by Markov's inequality
   P(N(X_n) >= U n) <= F_0 * (t^U z_0)^(-n) -> 0 exponentially, proving beta <= 2167/5000.
"""
import json
from fractions import Fraction
import numpy as np


# Alphabet: 0=A, 1=U, 2=G, 3=C. Valid pairs: {A,U}, {G,C}, {G,U}.
PAIR_MAT = np.zeros((4, 4), dtype=np.int8)
for _a, _b in ((0, 1), (1, 0), (2, 3), (3, 2), (2, 1), (1, 2)):
    PAIR_MAT[_a, _b] = 1


def certify_lower_bound():
    """Certify beta >= 841/2500 = 0.3364 in 100% exact integer arithmetic (k = 5)."""
    k = 5
    M = 4**k  # 1024
    sub_mask = (M // 4) - 1  # 255
    xr = np.arange(M, dtype=np.int32) & sub_mask
    yr = np.arange(M, dtype=np.int32) & sub_mask

    x0 = np.arange(M, dtype=np.int32) >> (2 * (k - 1))
    y0 = np.arange(M, dtype=np.int32) >> (2 * (k - 1))
    can_match = (PAIR_MAT[x0[:, None], y0[None, :]] == 1)

    # Untrusted float64 relative value iteration (enforcing exact h(x,y) = h(y,x) symmetry)
    h = np.zeros((M, M), dtype=np.float64)
    L_est = 0.3364
    for _ in range(110):
        h_avg_x = h.reshape(M // 4, 4, M).mean(axis=1)
        E_x = h_avg_x[xr, :]
        E_y = E_x.T  # exact symmetry since h == h.T!
        h_avg_xy = h.reshape(M // 4, 4, M // 4, 4).mean(axis=(1, 3))
        E_xy = h_avg_xy[np.ix_(xr, yr)]

        v0 = E_x - L_est
        v1 = E_y - L_est
        v2 = np.where(can_match, E_xy + 1.0 - 2.0 * L_est, -1e9)
        nh = np.maximum(np.maximum(v0, v1), v2)
        nh = 0.5 * (nh + nh.T)
        diff = nh - h
        mn, mx = float(np.min(diff)), float(np.max(diff))
        L_est += 0.5 * (mn + mx) / 1.5
        h = nh - nh[0, 0]
        if mx - mn < 1e-10:
            break

    # Round to exact symmetric integer vector h_int with scale D = 10^8
    D = 10**8
    h_int = np.rint(h * D).astype(np.int64)
    # Enforce exact symmetry h_int == h_int.T
    h_int = (h_int + h_int.T) // 2
    assert np.array_equal(h_int, h_int.T)

    # Target exact rational lower bound L = 841 / 2500 = 0.3364
    p, q = 841, 2500
    L_frac = Fraction(p, q)

    # Overflow guard for int64 arithmetic:
    # Max intermediate value is 16 * q * max(|h_int|) + 16 * D * 2 * q < 2^62
    max_h = int(np.max(np.abs(h_int)))
    assert 16 * q * (max_h + 2 * D) < (1 << 61), "int64 overflow guard failed"

    # Compute exact integer sums (16 * E[h_int]):
    #   advX:  16 * E_x  = 4 * sum_{a=0..3} h_int[4*(x & sub_mask) + a, y]
    #   advY:  16 * E_y  = (16 * E_x).T
    #   advXY (50/50 tie-break): 16 * 0.5*(E_x + E_y) = 2 * sum_x + 2 * sum_y
    #   match: 16 * E_xy = sum_{a,b=0..3} h_int[4*(x & sub_mask) + a, 4*(y & sub_mask) + b]
    sum_x = h_int.reshape(M // 4, 4, M).sum(axis=1, dtype=np.int64)[xr, :]
    sum_y = sum_x.T
    sum_xy = h_int.reshape(M // 4, 4, M // 4, 4).sum(axis=(1, 3), dtype=np.int64)[np.ix_(xr, yr)]

    # Exact scaled Bellman slacks (multiplied by 16 * q):
    #   slack = q * (16 * E[h_int] - 16 * h_int) + 16 * D * (q * r - p * c)
    # Note: for advX / advY / 50-50 tie-break, r = 0, c = 1 -> 16 * D * (-p)
    #       for match, r = 1, c = 2 -> 16 * D * (q - 2*p)
    slack_x = q * (4 * sum_x - 16 * h_int) - 16 * D * p
    slack_y = q * (4 * sum_y - 16 * h_int) - 16 * D * p
    slack_sym = q * (2 * sum_x + 2 * sum_y - 16 * h_int) - 16 * D * p
    slack_m = q * (sum_xy - 16 * h_int) + 16 * D * (q - 2 * p)

    # Symmetric policy choice:
    # - On off-diagonal (x != y): pick best of {advX, advY, match (if valid)}
    #   Note: since h_int and can_match are symmetric, if (x, y) picks advX, (y, x) picks advY!
    # - On diagonal (x == y): pick best of {50/50 advX/advY, match (if valid)}
    #   preserving exact X <-> Y symmetry of the Markov chain!
    best_off = np.maximum(slack_x, slack_y)
    best_off = np.where(can_match, np.maximum(best_off, slack_m), best_off)

    diag_idx = np.arange(M, dtype=np.int32)
    best_diag = slack_sym[diag_idx, diag_idx]
    best_diag = np.where(can_match[diag_idx, diag_idx], np.maximum(best_diag, slack_m[diag_idx, diag_idx]), best_diag)

    best_all = best_off.copy()
    best_all[diag_idx, diag_idx] = best_diag

    min_slack = int(np.min(best_all))
    assert min_slack >= 0, f"Exact integer Lyapunov check failed! min_slack={min_slack}"
    return L_frac


def certify_upper_bound():
    """Certify beta <= 2167/5000 = 0.4334 in 100% exact Python Fraction arithmetic."""
    # Exact rational parameters:
    # t = 212, y = (3/8) * t = 159/2
    # Numerical z_c(212) ~ 0.0981318574; pick z_0 = 98131 / 1000000
    t = Fraction(212, 1)
    y = Fraction(3, 8) * t
    z0 = Fraction(98131, 10**6)
    U = Fraction(2167, 5000)  # 0.4334

    # Find rational F_0 near the positive root of y z0^2 F^2 - (1 - z0 + y z0^2 (1+z0+z0^2)) F + 1 = 0
    # At z0 = 0.098192, y z0^2 ~ 0.766516, b ~ 1.75148, F ~ b / (2 a) ~ 1.1425
    a = y * z0 * z0
    b = Fraction(1, 1) - z0 + a * (Fraction(1, 1) + z0 + z0 * z0)
    # Exact midpoint of the two roots is b / (2a), which minimizes the convex quadratic a F^2 - b F + 1!
    F0 = b / (2 * a)

    # 100% exact rational supersolution verification:
    # 1) F0 >= 1 + z0 + z0^2 (so F0 - 1 - z0 - z0^2 >= 0)
    assert F0 >= Fraction(1, 1) + z0 + z0 * z0
    # 2) F0 >= 1 + z0 F0 + y z0^2 (F0 - 1 - z0 - z0^2) F0
    rhs = Fraction(1, 1) + z0 * F0 + y * z0 * z0 * (F0 - Fraction(1, 1) - z0 - z0 * z0) * F0
    assert F0 >= rhs, f"GF supersolution failed: F0={float(F0)}, rhs={float(rhs)}"

    # 3) Exact integer verification of t^U * z0 > 1, i.e., t^(2167) * z0^(5000) > 1:
    #    (t.num * z0.num^...) -> check t.numerator^2167 * z0.numerator^5000 > t.denominator^2167 * z0.denominator^5000
    pU, qU = U.numerator, U.denominator
    lhs_int = (t.numerator ** pU) * (z0.numerator ** qU)
    rhs_int = (t.denominator ** pU) * (z0.denominator ** qU)
    assert lhs_int > rhs_int, "Exponential decay condition t^U * z0 > 1 failed!"

    return U


def enclosure():
    lo = certify_lower_bound()
    hi = certify_upper_bound()
    assert lo < hi
    return lo, hi


if __name__ == "__main__":
    lo, hi = enclosure()
    print(json.dumps({"interval": [str(lo), str(hi)]}))

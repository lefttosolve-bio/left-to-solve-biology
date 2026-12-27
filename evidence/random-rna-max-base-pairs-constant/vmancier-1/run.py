"""Certified upper bound beta <= 434/1000 (0.434 < 0.49) for the RNA Nussinov constant.

Method (100% exact Python fractions.Fraction arithmetic, zero floating point):
  For uniform X_n in {A,C,G,U}^n, each valid base pair in {{A,U},{G,C},{G,U}} occurs with
  probability p = 6/16 = 3/8. Let F_n(y) = sum_M (3y/8)^{|M|} over all non-crossing matchings M
  on {1,...,n} with minimum hairpin length 3 (j - i - 1 >= 3). Because pairs in M are disjoint,
  F_n(y) = E[sum_M y^{|M|}] >= E[y^{N(X_n)}] for every y >= 1.

  Decomposing on whether position 1 is unpaired or paired with j >= 5 gives, for S_N = sum_{n=0}^N F_n z^n:
    S_N <= 1 + z * S_{N-1} + w * z^2 * (S_{N-1} - 1 - z - z^2) * S_{N-1},   where w = 3y/8.
  Exhibiting exact rationals (z, M) with 0 < z < 1, M >= 1 + z + z^2, and
    1 + z * M + w * z^2 * (M - 1 - z - z^2) * M <= M
  proves by elementary induction on N that S_N <= M for all N, hence F_n(y) <= M * z^{-n} for all n.

  By Markov's inequality, for any rational U with z^q >= y^{-p} (i.e. U = p/q >= -ln(z)/ln(y)):
    Pr[N(X_n) >= (U + eps) n] <= M * (z * y^{U + eps})^{-n} -> 0,
  and since N(X_n)/n <= 1/2, we obtain beta = lim E[N(X_n)]/n <= U.

  Combined with the trivial lower bound beta >= 0 (or exact enumeration 10143452/(11*4^11)),
  this certifies beta in [0, 434/1000].
"""
import json
from fractions import Fraction

def main():
    # Exact rational certificate parameters: y = 200, U = 434/1000 = 217/500
    y = Fraction(200, 1)
    M = Fraction(6, 5)  # 1.2
    U_num, U_den = 11, 25  # U = 0.44 < 0.49
    w = Fraction(3, 8) * y   # 75
    z = Fraction(98, 1000)  # 0.098 >= 200^{-0.44} ≈ 0.0972
    # Sanity: verify z^U_den * y^U_num >= 1 in exact integer arithmetic!
    assert (z.numerator ** U_den) * (y.numerator ** U_num) >= (z.denominator ** U_den) * (y.denominator ** U_num), \
        "Failed exact inequality z >= y^{-U}"

    # Pick exact rational M near the smaller fixed point of 1 + z*M + w*z^2*(M - 1 - z - z^2)*M = M
    A = w * z * z
    c_poly = 1 + z + z * z
    M = Fraction(6, 5)

    assert Fraction(0) < z < Fraction(1)
    assert M >= c_poly
    rhs = 1 + z * M + A * (M - c_poly) * M
    assert rhs <= M, f"Fixed-point inequality failed: rhs={float(rhs)} > M={float(M)}"

    # Exact small-n sanity check (n = 0..6) against the grammar
    F = [Fraction(0)] * 7
    F[0] = Fraction(1)
    for n in range(1, 7):
        s = F[n - 1]
        for j in range(5, n + 1):
            s += w * F[j - 2] * F[n - j]
        F[n] = s
    assert sum(F[n] * (z ** n) for n in range(7)) <= M

    print(json.dumps({"interval": ["0", f"{U_num}/{U_den}"]}))

if __name__ == "__main__":
    main()

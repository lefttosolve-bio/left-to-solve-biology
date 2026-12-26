"""Certified positive-volume parameter box for global asymptotic stability of SAIRS (Conjecture 15)
strictly inside beta_A > delta_I and R0 > 1, via Li-Muldowney's Bendixson criterion.

Model on the compact positively invariant simplex Delta_3 = {(S,A,I) >= 0 : S+A+I <= 1} (R = 1-S-A-I):
  S' = mu - (beta_A A + beta_I I) S - (mu + nu + gamma) S - gamma A - gamma I + gamma
  A' = (beta_A A + beta_I I) S - (alpha + delta_A + mu) A
  I' = alpha A - (delta_I + mu) I

Theorem (Li & Muldowney 1996, SIAM J. Math. Anal. 27, 1105-1116):
  For R0 > 1 the unique endemic equilibrium x* is globally asymptotically stable in the interior
  of Delta_3 whenever there exists a constant invertible matrix P (here P = diag(1/2, 1, 1))
  such that the Lozinskii measure mu_inf(P J^[2](x) P^-1) <= -eps < 0 uniformly on Delta_3.
  Because J^[2] is affine-linear in (S, A, I), mu_inf is convex in (S, A, I); therefore checking
  the 4 vertices of Delta_3 certifies the bound on the ENTIRE simplex Delta_3.

Verification (100% exact Python fractions.Fraction interval arithmetic, zero floating point):
  On the 8D positive-volume rational box B = prod_k [lo_k, hi_k] centered at
    (mu, nu, gamma, alpha, delta_A, delta_I, beta_A, beta_I) = (1/2, 1/10, 1/2, 1/10, 1/2, 1, 3/2, 1/10)
  with half-width r = 1/100 (volume = (1/50)^8 = 1/39062500000000):
    1. Every parameter is strictly positive.
    2. min(beta_A) > max(delta_I) (strictly inside beta_A > delta_I).
    3. Lower bound on R0 over B is strictly > 1.
    4. Exact interval upper bound on mu_inf(P J^[2](x) P^-1) over B and all 4 vertices of Delta_3
       is strictly < 0.
  The program outputs the certified box volume {"interval": ["1/39062500000000", "1/39062500000000"]}.
"""
import json
from fractions import Fraction

def iv_add(a, b): return (a[0] + b[0], a[1] + b[1])
def iv_sub(a, b): return (a[0] - b[1], a[1] - b[0])
def iv_neg(a): return (-a[1], -a[0])
def iv_mul(a, b):
    p = (a[0]*b[0], a[0]*b[1], a[1]*b[0], a[1]*b[1])
    return (min(p), max(p))
def iv_div_pos(a, b):
    assert b[0] > 0
    return (a[0] / b[1], a[1] / b[0])
def iv_abs_max(a):
    return max(abs(a[0]), abs(a[1]))

def main():
    r = Fraction(1, 100)
    center = {
        "mu":      Fraction(1, 2),
        "nu":      Fraction(1, 10),
        "gamma":   Fraction(1, 2),
        "alpha":   Fraction(1, 10),
        "delta_A": Fraction(1, 2),
        "delta_I": Fraction(1, 1),
        "beta_A":  Fraction(3, 2),
        "beta_I":  Fraction(1, 10),
    }
    box = {k: (v - r, v + r) for k, v in center.items()}

    # 1. Positivity of all parameters
    for k, (lo, hi) in box.items():
        assert lo > 0 and lo < hi, f"Invalid interval for {k}"

    # 2. Strictly inside beta_A > delta_I
    assert box["beta_A"][0] > box["delta_I"][1], "Box not strictly inside beta_A > delta_I"

    # 3. Exact interval lower bound on R0 > 1
    mu, nu, gamma = box["mu"], box["nu"], box["gamma"]
    alpha, dA, dI = box["alpha"], box["delta_A"], box["delta_I"]
    bA, bI = box["beta_A"], box["beta_I"]
    R0_iv = iv_mul(
        iv_div_pos(iv_add(bA, iv_div_pos(iv_mul(alpha, bI), iv_add(dI, mu))), iv_add(alpha, iv_add(dA, mu))),
        iv_div_pos(iv_add(gamma, mu), iv_add(nu, iv_add(gamma, mu))),
    )
    assert R0_iv[0] > Fraction(1), f"R0 lower bound <= 1: {R0_iv[0]}"

    # 4. Exact Li-Muldowney bound mu_inf(P J^[2] P^-1) < 0 on all 4 vertices of Delta_3
    d = [Fraction(1, 2), Fraction(1, 1), Fraction(1, 1)]
    verts = [
        (Fraction(0), Fraction(0), Fraction(0)),
        (Fraction(1), Fraction(0), Fraction(0)),
        (Fraction(0), Fraction(1), Fraction(0)),
        (Fraction(0), Fraction(0), Fraction(1)),
    ]
    max_mu = None
    for S_v, A_v, I_v in verts:
        S, A, I = (S_v, S_v), (A_v, A_v), (I_v, I_v)
        lam = iv_add(iv_mul(bA, A), iv_mul(bI, I))
        J11 = iv_sub(iv_neg(lam), iv_add(mu, iv_add(nu, gamma)))
        J12 = iv_sub(iv_neg(iv_mul(bA, S)), gamma)
        J13 = iv_sub(iv_neg(iv_mul(bI, S)), gamma)
        J21 = lam
        J22 = iv_sub(iv_mul(bA, S), iv_add(alpha, iv_add(dA, mu)))
        J23 = iv_mul(bI, S)
        J31 = (Fraction(0), Fraction(0))
        J32 = alpha
        J33 = iv_neg(iv_add(dI, mu))

        J2 = [
            [iv_add(J11, J22), J23, iv_neg(J13)],
            [J32, iv_add(J11, J33), J12],
            [iv_neg(J31), J21, iv_add(J22, J33)],
        ]
        for i in range(3):
            row_hi = J2[i][i][1]
            for j in range(3):
                if j != i:
                    row_hi += iv_abs_max(J2[i][j]) * d[i] / d[j]
            if max_mu is None or row_hi > max_mu:
                max_mu = row_hi

    assert max_mu < Fraction(0), f"Li-Muldowney bound failed: max_mu = {max_mu}"

    vol = (2 * r) ** len(box)
    print(json.dumps({"interval": [f"{vol.numerator}/{vol.denominator}", f"{vol.numerator}/{vol.denominator}"]}))

if __name__ == "__main__":
    main()

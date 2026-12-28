#!/usr/bin/env python3
"""
Certified global asymptotic stability of the endemic equilibrium of the SAIRS
model with vaccination (Ottaviano, Sensi & Sottile, Nonlinear Anal. RWA 65,
2022, Conjecture 15) on an explicit positive-volume 8-dimensional rational
parameter box strictly inside {beta_A >= delta_I, R_0 > 1}.

Method:
  Constant-matrix Li-Muldowney (1996, Theorem 3.5) second additive compound
  Bendixson criterion, verified in 100% exact rational arithmetic (Fraction)
  using bilinear convexity of H(p, x) = -eps*I - 1/2*(M + M^T) over the
  2^8 = 256 parameter box corners and the 6 extreme vertices of the compact
  globally attracting absorbing polytope Omega_bar = {S,A,I >= 0, S+A+I <= 1,
  S <= S_max_hi}.

Outputs the exact 8D Lebesgue volume of the certified box as
{"interval": ["96", "96"]} on the final stdout line.
"""

from fractions import Fraction
import json


# 8D parameter box B = prod_k [lo_k, hi_k] for:
# (mu, nu, gamma, alpha, delta_A, delta_I, beta_A, beta_I)
PARAM_NAMES = ("mu", "nu", "gamma", "alpha", "delta_A", "delta_I", "beta_A", "beta_I")
BOX_LO = (
    Fraction(2),   # mu
    Fraction(2),   # nu
    Fraction(8),   # gamma
    Fraction(2),   # alpha
    Fraction(1),   # delta_A
    Fraction(1),   # delta_I
    Fraction(4),   # beta_A
    Fraction(20),  # beta_I
)
BOX_HI = (
    Fraction(3),   # mu
    Fraction(4),   # nu
    Fraction(12),  # gamma
    Fraction(3),   # alpha
    Fraction(2),   # delta_A
    Fraction(2),   # delta_I
    Fraction(6),   # beta_A
    Fraction(26),  # beta_I
)

# Constant nonsingular integer similarity matrix P (det(P) = 204 != 0)
P_MAT = (
    (Fraction(2), Fraction(0), Fraction(0)),
    (Fraction(2), Fraction(9), Fraction(2)),
    (Fraction(0), Fraction(3), Fraction(12)),
)

# Certified uniform Lozinskii l2-measure margin: mu_2(P J^[2] P^-1) < -EPS
EPS = Fraction(2)


def mat_det3(M):
    return (
        M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1])
        - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
        + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0])
    )


def mat_inv3(M):
    d = mat_det3(M)
    assert d != 0, "Matrix P must be nonsingular"
    c00 = M[1][1] * M[2][2] - M[1][2] * M[2][1]
    c01 = -(M[1][0] * M[2][2] - M[1][2] * M[2][0])
    c02 = M[1][0] * M[2][1] - M[1][1] * M[2][0]
    c10 = -(M[0][1] * M[2][2] - M[0][2] * M[2][1])
    c11 = M[0][0] * M[2][2] - M[0][2] * M[2][0]
    c12 = -(M[0][0] * M[2][1] - M[0][1] * M[2][0])
    c20 = M[0][1] * M[1][2] - M[0][2] * M[1][1]
    c21 = -(M[0][0] * M[1][2] - M[0][2] * M[1][0])
    c22 = M[0][0] * M[1][1] - M[0][1] * M[1][0]
    return (
        (c00 / d, c10 / d, c20 / d),
        (c01 / d, c11 / d, c21 / d),
        (c02 / d, c12 / d, c22 / d),
    )


def mat_mul3(A, B):
    return tuple(
        tuple(sum(A[i][k] * B[k][j] for k in range(3)) for j in range(3))
        for i in range(3)
    )


def is_spd3_sylvester(H):
    """Exact Sylvester's criterion for a symmetric 3x3 Fraction matrix H > 0."""
    for i in range(3):
        for j in range(3):
            assert H[i][j] == H[j][i], "Matrix H is not symmetric"
    m1 = H[0][0]
    m2 = H[0][0] * H[1][1] - H[0][1] * H[1][0]
    m3 = mat_det3(H)
    return (m1 > 0) and (m2 > 0) and (m3 > 0), (m1, m2, m3)


def J2_matrix(p, S, A, I):
    """Second additive compound J^[2](p; S, A, I) of the reduced 3D SAIRS ODE."""
    mu, nu, gam, alp, dA, dI, bA, bI = p
    lam = bA * A + bI * I
    dS = mu + nu + gam
    DA = alp + dA + mu
    DI = dI + mu
    return (
        (-lam - dS + bA * S - DA, bI * S, bI * S + gam),
        (alp, -lam - dS - DI, -bA * S - gam),
        (Fraction(0), lam, bA * S - DA - DI),
    )


def main():
    # 1. Verify positive volume and strict inclusion in {all > 0, beta_A >= delta_I}
    vol = Fraction(1)
    for name, lo, hi in zip(PARAM_NAMES, BOX_LO, BOX_HI):
        assert lo > 0, f"{name} lower bound must be > 0"
        assert hi > lo, f"{name} interval must be non-degenerate"
        vol *= (hi - lo)
    assert BOX_LO[6] >= BOX_HI[5], "Box must lie inside beta_A >= delta_I"
    assert BOX_LO[6] > BOX_HI[5], "Strictly beta_A > delta_I throughout box"

    mu_lo, nu_lo, gam_lo, alp_lo, dA_lo, dI_lo, bA_lo, bI_lo = BOX_LO
    mu_hi, nu_hi, gam_hi, alp_hi, dA_hi, dI_hi, bA_hi, bI_hi = BOX_HI

    # 2. Exact rational interval enclosure of S_max = (mu + gamma)/(mu + nu + gamma)
    #    Note S_max = 1 / (1 + nu/(mu + gamma)) is strictly increasing in (mu+gamma)
    #    and strictly decreasing in nu.
    Smax_lo = (mu_lo + gam_lo) / (mu_lo + gam_lo + nu_hi)
    Smax_hi = (mu_hi + gam_hi) / (mu_hi + gam_hi + nu_lo)
    assert Fraction(0) < Smax_lo < Smax_hi < Fraction(1)

    # 3. Exact rational interval enclosure of R_0 over the entire box B:
    #    R_0 = (beta_A + alpha*beta_I/(delta_I + mu)) * S_max / (alpha + delta_A + mu)
    beta_eff_lo = bA_lo + (alp_lo * bI_lo) / (dI_hi + mu_hi)
    beta_eff_hi = bA_hi + (alp_hi * bI_hi) / (dI_lo + mu_lo)
    DA_lo = alp_lo + dA_lo + mu_lo
    DA_hi = alp_hi + dA_hi + mu_hi
    R0_lo = beta_eff_lo * Smax_lo / DA_hi
    R0_hi = beta_eff_hi * Smax_hi / DA_lo
    assert R0_lo > Fraction(1), f"Failed uniform R_0 > 1: R0_lo = {R0_lo}"

    # 4. Exact rational interval enclosure & uniqueness of endemic equilibrium x* = (S*, A*, I*, R*)
    #    For R_0 > 1, A* = 0 gives only the DFE; for A* > 0, the equilibrium equations
    #    uniquely determine:
    #      S* = S_max / R_0,
    #      A* = (1 - 1/R_0) / (1 + alpha/(delta_I+mu) + (delta_A + alpha*delta_I/(delta_I+mu))/(gamma+mu)),
    #      I* = (alpha/(delta_I+mu)) * A*,
    #      R* = (nu*S* + (delta_A + alpha*delta_I/(delta_I+mu))*A*) / (gamma+mu).
    S_star_lo = Smax_lo / R0_hi
    S_star_hi = Smax_hi / R0_lo
    ratio_IA_lo = alp_lo / (dI_hi + mu_hi)
    ratio_IA_hi = alp_hi / (dI_lo + mu_lo)
    rec_lo = dA_lo + ratio_IA_lo * dI_lo
    rec_hi = dA_hi + ratio_IA_hi * dI_hi
    denom_A_lo = Fraction(1) + ratio_IA_lo + rec_lo / (gam_hi + mu_hi)
    denom_A_hi = Fraction(1) + ratio_IA_hi + rec_hi / (gam_lo + mu_lo)
    A_star_lo = (Fraction(1) - Fraction(1) / R0_lo) / denom_A_hi
    A_star_hi = (Fraction(1) - Fraction(1) / R0_hi) / denom_A_lo
    I_star_lo = ratio_IA_lo * A_star_lo
    I_star_hi = ratio_IA_hi * A_star_hi
    R_star_lo = (nu_lo * S_star_lo + rec_lo * A_star_lo) / (gam_hi + mu_hi)
    R_star_hi = (nu_hi * S_star_hi + rec_hi * A_star_hi) / (gam_lo + mu_lo)

    assert Fraction(0) < S_star_lo <= S_star_hi < Smax_hi
    assert Fraction(0) < A_star_lo <= A_star_hi < Fraction(1)
    assert Fraction(0) < I_star_lo <= I_star_hi < Fraction(1)
    assert Fraction(0) < R_star_lo <= R_star_hi < Fraction(1)

    # 5. Exact inverse of P and verification P * P^-1 = I
    P_inv = mat_inv3(P_MAT)
    prod = mat_mul3(P_MAT, P_inv)
    for i in range(3):
        for j in range(3):
            assert prod[i][j] == (Fraction(1) if i == j else Fraction(0))

    # 6. Six exact extreme vertices of the compact globally attracting polytope
    #    Omega_bar = {(S, A, I) >= 0 : S + A + I <= 1, S <= Smax_hi}
    vertices = (
        (Fraction(0), Fraction(0), Fraction(0)),
        (Smax_hi, Fraction(0), Fraction(0)),
        (Fraction(0), Fraction(1), Fraction(0)),
        (Fraction(0), Fraction(0), Fraction(1)),
        (Smax_hi, Fraction(1) - Smax_hi, Fraction(0)),
        (Smax_hi, Fraction(0), Fraction(1) - Smax_hi),
    )

    # 7. Bilinear convexity check across all 2^8 = 256 parameter corners x 6 vertices = 1,536 pairs:
    #    Verify H(p_c, v) = -EPS * I - 1/2 * (P J^[2](p_c, v) P^-1 + (P J^[2](p_c, v) P^-1)^T) > 0
    #    in exact Fraction arithmetic via Sylvester's criterion.
    half = Fraction(1, 2)
    min_m1 = min_m2 = min_m3 = None
    checks = 0
    for mask in range(256):
        p = tuple(BOX_HI[k] if (mask >> k) & 1 else BOX_LO[k] for k in range(8))
        for v in vertices:
            J2 = J2_matrix(p, *v)
            M = mat_mul3(mat_mul3(P_MAT, J2), P_inv)
            H = tuple(
                tuple(
                    (-EPS if i == j else Fraction(0)) - half * (M[i][j] + M[j][i])
                    for j in range(3)
                )
                for i in range(3)
            )
            ok, (m1, m2, m3) = is_spd3_sylvester(H)
            assert ok, f"Sylvester SPD check failed at mask={mask}, v={v}: minors={(m1, m2, m3)}"
            if min_m1 is None or m1 < min_m1:
                min_m1 = m1
            if min_m2 is None or m2 < min_m2:
                min_m2 = m2
            if min_m3 is None or m3 < min_m3:
                min_m3 = m3
            checks += 1

    print("SAIRS Global Stability Certificate (Ottaviano-Sensi-Sottile Conjecture 15)")
    print("8D Rational Box B (mu, nu, gamma, alpha, delta_A, delta_I, beta_A, beta_I):")
    for name, lo, hi in zip(PARAM_NAMES, BOX_LO, BOX_HI):
        print(f"  {name:8s} in [{lo}, {hi}]")
    print(f"Exact 8D volume: {vol}")
    print(f"Strict gap check: beta_A >= {bA_lo} > {dI_hi} >= delta_I (beta_A >= 2*delta_I)")
    print(f"Uniform S_max enclosure: [{Smax_lo}, {Smax_hi}]")
    print(f"Uniform R_0 enclosure:   [{R0_lo}, {R0_hi}] (strictly > 1)")
    print(f"Unique endemic equilibrium enclosures:")
    print(f"  S* in [{S_star_lo}, {S_star_hi}]")
    print(f"  A* in [{A_star_lo}, {A_star_hi}]")
    print(f"  I* in [{I_star_lo}, {I_star_hi}]")
    print(f"  R* in [{R_star_lo}, {R_star_hi}]")
    print(f"Constant matrix P (det={mat_det3(P_MAT)}): {[[int(x) for x in r] for r in P_MAT]}")
    print(f"Bilinear convexity Sylvester checks passed: {checks}/1536 (uniform mu_2 < -{EPS})")
    print(f"Minimum Sylvester leading minors across all 1536 extremes:")
    print(f"  min m1 = {float(min_m1):.6f}, min m2 = {float(min_m2):.6f}, min m3 = {float(min_m3):.6f}")
    print(json.dumps({"interval": [str(vol), str(vol)]}))


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Certified Li-Muldowney global asymptotic stability proof on an 8D rational
parameter box of volume 15360 for the SAIRS model (Ottaviano-Sensi-Sottile
Conjecture 15) strictly inside beta_A >= 4*delta_I, R_0 > 1.

Uses 100% exact Python fractions.Fraction arithmetic (zero floating-point trust).
"""

from fractions import Fraction
import itertools
import json

# 8D parameter box B = prod_k [lo_k, hi_k] for (mu, nu, gamma, alpha, delta_A, delta_I, beta_A, beta_I)
PARAM_NAMES = ("mu", "nu", "gamma", "alpha", "delta_A", "delta_I", "beta_A", "beta_I")
BOX = [
    (Fraction(1, 2), Fraction(1)),    # mu      width = 1/2
    (Fraction(16), Fraction(24)),     # nu      width = 8
    (Fraction(6), Fraction(10)),      # gamma   width = 4
    (Fraction(10), Fraction(18)),     # alpha   width = 8
    (Fraction(1), Fraction(5)),       # delta_A width = 4
    (Fraction(1, 2), Fraction(1)),    # delta_I width = 1/2
    (Fraction(4), Fraction(10)),      # beta_A  width = 6   (beta_A >= 4*delta_I)
    (Fraction(25), Fraction(35)),     # beta_I  width = 10
]

# Absorbing-set upper bound S <= S_hi, constant metric G = P^T P = I_3, margin eps = 1/100
S_HI = Fraction(1, 2)
G_DIAG = (Fraction(1), Fraction(1), Fraction(1))
EPS = Fraction(1, 100)


def J2_matrix(p, x):
    """Exact 2nd additive compound matrix J^[2](p, x) of the reduced 3D SAIRS ODE."""
    mu, nu, gam, alp, dA, dI, bA, bI = p
    S, A, I = x
    lam = bA * A + bI * I
    j11 = -(mu + nu + gam + lam)
    j12 = -(bA * S + gam)
    j13 = -(bI * S + gam)
    j21 = lam
    j22 = bA * S - (alp + dA + mu)
    j23 = bI * S
    j31 = Fraction(0)
    j32 = alp
    j33 = -(dI + mu)
    return [
        [j11 + j22, j23, -j13],
        [j32, j11 + j33, j12],
        [-j31, j21, j22 + j33],
    ]


def verify():
    # 1. Exact box positivity, non-degeneracy, and 8D volume
    vol = Fraction(1)
    for name, (lo, hi) in zip(PARAM_NAMES, BOX):
        assert lo > 0 and hi > lo, f"Invalid interval for {name}: [{lo}, {hi}]"
        vol *= (hi - lo)
    assert vol == Fraction(15360), f"Unexpected volume: {vol}"

    # 2. Strict containment inside beta_A >= delta_I (in fact beta_A >= 4 * delta_I)
    assert BOX[6][0] >= 4 * BOX[5][1], "Box not inside beta_A >= 4*delta_I"

    # 3. Uniform absorbing-set bound S <= S_HI < 1:
    #    S_0(p) = (mu + gamma) / (mu + nu + gamma) = 1 - nu / (mu + nu + gamma)
    #    is strictly increasing in mu, gamma and strictly decreasing in nu.
    S0_sup = (BOX[0][1] + BOX[2][1]) / (BOX[0][1] + BOX[1][0] + BOX[2][1])
    assert S0_sup < S_HI < Fraction(1), f"Absorbing bound failed: S0_sup={S0_sup} vs S_HI={S_HI}"
    # On S = S_HI, S' <= (mu + gamma) - (mu + nu + gamma)*S_HI <= -c_S < 0:
    # (mu + gamma) - (mu + nu + gamma)*S_HI = (1 - S_HI)*(mu + gamma) - S_HI*nu
    S_prime_hi = (1 - S_HI) * (BOX[0][1] + BOX[2][1]) - S_HI * BOX[1][0]
    assert S_prime_hi < 0, f"S' not strictly negative on S=S_HI: {S_prime_hi}"

    # 4. Uniform R_0(p) > 1 over the entire 8D box:
    #    R_0 = (beta_A + alpha*beta_I/(delta_I + mu)) * (gamma + mu) / ((alpha + delta_A + mu)*(nu + gamma + mu))
    #    Since (gamma+mu)/(nu+gamma+mu) is increasing in (gamma+mu) and decreasing in nu,
    #    its minimum over the box is at (lo_gamma + lo_mu) / (hi_nu + lo_gamma + lo_mu).
    R0_lb = (
        (BOX[6][0] + BOX[3][0] * BOX[7][0] / (BOX[5][1] + BOX[0][1]))
        * (BOX[2][0] + BOX[0][0])
        / ((BOX[3][1] + BOX[4][1] + BOX[0][1]) * (BOX[1][1] + BOX[2][0] + BOX[0][0]))
    )
    assert R0_lb > Fraction(1), f"R0_lb = {R0_lb} <= 1"

    # 5. Endemic equilibrium enclosure over the box:
    #    At x* = (S*, A*, I*), S* = (alpha + delta_A + mu) / (beta_A + alpha*beta_I/(delta_I + mu)) = S_0 / R_0.
    #    Hence 0 < S*_lo <= S* <= S*_hi < S_0 <= S0_sup < S_HI < 1, guaranteeing unique x* in int(Delta_abs).
    S_star_hi = S0_sup / R0_lb
    assert Fraction(0) < S_star_hi < S_HI, f"Endemic S* not strictly inside absorbing set: {S_star_hi}"

    # 6. Exact Li-Muldowney 2nd-compound Sylvester minors across all 6 * 256 = 1536 extreme pairs:
    #    M(p, x) = -(G J^[2](p, x) + J^[2](p, x)^T G) - 2*EPS*G is affine in x for fixed p,
    #    and affine in p for fixed x. By convexity of the PSD/PD cone, M(p, x) > 0 for all
    #    (p, x) in B x Delta_abs(S_HI) iff M(c, v) > 0 at all 256 corners c of B and all 6 vertices v of Delta_abs.
    verts = [
        (Fraction(0), Fraction(0), Fraction(0)),
        (Fraction(0), Fraction(1), Fraction(0)),
        (Fraction(0), Fraction(0), Fraction(1)),
        (S_HI, Fraction(0), Fraction(0)),
        (S_HI, Fraction(1) - S_HI, Fraction(0)),
        (S_HI, Fraction(0), Fraction(1) - S_HI),
    ]
    g1, g2, g3 = G_DIAG
    checked = 0
    min_d1 = min_d2 = min_d3 = None

    for corner in itertools.product(*BOX):
        for v in verts:
            J2 = J2_matrix(corner, v)
            m11 = -2 * g1 * (J2[0][0] + EPS)
            m22 = -2 * g2 * (J2[1][1] + EPS)
            m33 = -2 * g3 * (J2[2][2] + EPS)
            m12 = -(g1 * J2[0][1] + g2 * J2[1][0])
            m13 = -(g1 * J2[0][2] + g3 * J2[2][0])
            m23 = -(g2 * J2[1][2] + g3 * J2[2][1])

            d1 = m11
            d2 = m11 * m22 - m12 * m12
            d3 = (
                m11 * (m22 * m33 - m23 * m23)
                - m12 * (m12 * m33 - m23 * m13)
                + m13 * (m12 * m23 - m22 * m13)
            )
            assert d1 > 0 and d2 > 0 and d3 > 0, (
                f"Sylvester minor failed at corner={corner}, v={v}: d1={d1}, d2={d2}, d3={d3}"
            )
            if min_d3 is None or d3 < min_d3:
                min_d1, min_d2, min_d3 = d1, d2, d3
            checked += 1

    assert checked == 1536
    result = {
        "interval": [str(vol), str(vol)],
        "volume": str(vol),
        "R0_lower_bound": str(R0_lb),
        "S0_sup": str(S0_sup),
        "S_hi": str(S_HI),
        "S_prime_max_on_face": str(S_prime_hi),
        "S_star_upper_bound": str(S_star_hi),
        "epsilon": str(EPS),
        "extreme_pairs_checked": checked,
        "min_sylvester_d3": str(min_d3),
    }
    print(json.dumps(result))


if __name__ == "__main__":
    verify()

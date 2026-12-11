"""Certified global-stability box for the SAIRS model (Ottaviano-Sensi-Sottile Conjecture 15)
(https://lefttosolve.com/biology/p/sairs-global-stability-conjecture).

Certifies in exact rational arithmetic (fractions.Fraction only, zero floats)
that for every parameter tuple in an explicit positive-volume 8D rational box B
contained in {beta_A >= delta_I, R_0 > 1}, the unique endemic equilibrium x* is
globally asymptotically stable in the interior of the invariant simplex Delta.

Method: Li-Muldowney second-additive-compound Bendixson criterion with constant
diagonal metric P = diag(1, 1, 4/5) (so P_f P^{-1} = 0). Because every entry and
off-diagonal modulus of P J^[2](S, A, I) P^{-1} is affine in (S, A, I) on Delta,
the L^inf Lozinskii measure on all of Delta is bounded above by the maximum over
the 4 vertices (0,0,0), (1,0,0), (0,1,0), (0,0,1) of Delta. Evaluating worst-case
interval bounds over the 8D box at all 4 vertices yields mu_inf <= -17/200 < 0.

Prints the certified 8D box volume V = 1/16000000000 as {"interval": [V, V]}.
"""
import json
from fractions import Fraction

BOX = {
    "mu": (Fraction(1), Fraction(21, 20)),
    "nu": (Fraction(1, 100), Fraction(1, 50)),
    "gamma": (Fraction(1, 10), Fraction(3, 20)),
    "alpha": (Fraction(1, 10), Fraction(3, 20)),
    "delta_A": (Fraction(1), Fraction(21, 20)),
    "delta_I": (Fraction(2), Fraction(21, 10)),
    "beta_A": (Fraction(12, 5), Fraction(13, 5)),
    "beta_I": (Fraction(1, 10), Fraction(3, 20)),
}

P_DIAG = (Fraction(1), Fraction(1), Fraction(4, 5))


def verify_box():
    vol = Fraction(1)
    for k, (lo, hi) in BOX.items():
        assert lo > 0 and hi > lo, f"box edge for {k} must be strictly positive"
        vol *= (hi - lo)

    mu_lo, mu_hi = BOX["mu"]
    nu_lo, nu_hi = BOX["nu"]
    g_lo, g_hi = BOX["gamma"]
    a_lo, a_hi = BOX["alpha"]
    dA_lo, dA_hi = BOX["delta_A"]
    dI_lo, dI_hi = BOX["delta_I"]
    bA_lo, bA_hi = BOX["beta_A"]
    bI_lo, bI_hi = BOX["beta_I"]

    # 1. Uniformly beyond the known beta_A < delta_I region
    assert bA_lo >= dI_hi, "box must satisfy beta_A >= delta_I everywhere"

    # 2. Uniform lower bound R_0 > 1 over the entire box.
    # R0 = (beta_A + alpha*beta_I/(delta_I + mu)) * ((gamma + mu)/(nu + gamma + mu)) / (alpha + delta_A + mu)
    # Note (gamma+mu)/(nu+gamma+mu) = 1 - nu/(nu+gamma+mu) is strictly increasing in gamma and mu,
    # Wait: check monotonicity in mu! Both (gamma+mu)/(nu+gamma+mu) and 1/(alpha+delta_A+mu) depend on mu,
    # so bound numerator factors from below using mu_lo, and denominator factors from above using mu_hi!
    num_min = (bA_lo + (a_lo * bI_lo) / (dI_hi + mu_hi)) * (g_lo + mu_lo)
    den_max = (a_hi + dA_hi + mu_hi) * (nu_hi + g_lo + mu_lo)
    # Wait: (gamma+mu)/(nu+gamma+mu) is minimized at gamma=g_lo and mu=mu_lo?
    # Check: (gamma+mu)/(nu+gamma+mu) = 1 - nu/(nu+gamma+mu) is minimized when gamma+mu is as small as possible (g_lo + mu_lo)
    # and nu is as large as possible (nu_hi)!
    # Meanwhile (alpha*beta_I)/(delta_I+mu) and 1/(alpha+delta_A+mu) are minimized at mu=mu_hi!
    # Multiplying independent lower bounds (all factors > 0) gives a sound lower bound for R_0!
    R0_min = ((bA_lo + (a_lo * bI_lo) / (dI_hi + mu_hi)) / (a_hi + dA_hi + mu_hi)) * ((g_lo + mu_lo) / (nu_hi + g_lo + mu_lo))
    assert R0_min > 1, f"R0_min must exceed 1, got {R0_min}"

    # 3. Endemic equilibrium enclosure inside interior of Delta
    S_dfe_min = (g_lo + mu_lo) / (nu_hi + g_lo + mu_lo)
    S_dfe_max = (g_hi + mu_hi) / (nu_lo + g_hi + mu_hi)
    S_star_min = (a_lo + dA_lo + mu_lo) / (bA_hi + (a_hi * bI_hi) / (dI_lo + mu_lo))
    S_star_max = (a_hi + dA_hi + mu_hi) / (bA_lo + (a_lo * bI_lo) / (dI_hi + mu_hi))
    assert 0 < S_star_min <= S_star_max < S_dfe_min <= S_dfe_max < 1

    # 4. Li-Muldowney Lozinskii measure bound over all 4 vertices of Delta
    p1, p2, p3 = P_DIAG
    max_row_sum = Fraction(-1000)
    vertex_bounds = []
    for S, A, I in [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)]:
        # Row 1: (bA*S - bA*A - bI*I - (a + dA + 2*mu + nu + g)) + (p1/p2)*(bI*S) + (p1/p3)*(bI*S + g)
        r1 = (
            bA_hi * S - bA_lo * A - bI_lo * I
            - (a_lo + dA_lo + 2 * mu_lo + nu_lo + g_lo)
            + (p1 / p2) * (bI_hi * S)
            + (p1 / p3) * (bI_hi * S + g_hi)
        )
        # Row 2: (-bA*A - bI*I - (dI + 2*mu + nu + g)) + (p2/p1)*a + (p2/p3)*(bA*S + g)
        r2 = (
            -bA_lo * A - bI_lo * I
            - (dI_lo + 2 * mu_lo + nu_lo + g_lo)
            + (p2 / p1) * a_hi
            + (p2 / p3) * (bA_hi * S + g_hi)
        )
        # Row 3: (bA*S - (a + dA + dI + 2*mu)) + (p3/p2)*(bA*A + bI*I)
        r3 = (
            bA_hi * S
            - (a_lo + dA_lo + dI_lo + 2 * mu_lo)
            + (p3 / p2) * (bA_hi * A + bI_hi * I)
        )
        vmax = max(r1, r2, r3)
        max_row_sum = max(max_row_sum, vmax)
        vertex_bounds.append(((S, A, I), r1, r2, r3))

    assert max_row_sum <= Fraction(-17, 200), f"Lozinskii bound not strictly negative: {max_row_sum}"

    print(f"SAIRS 8D Box volume V = {vol}")
    print(f"beta_A_min = {bA_lo} >= delta_I_max = {dI_hi}; R0_min = {R0_min} > 1")
    print(f"Endemic S* in [{S_star_min}, {S_star_max}] subset (0, S_dfe_min={S_dfe_min})")
    for v, r1, r2, r3 in vertex_bounds:
        print(f"  Vertex {v}: row sums <= ({r1}, {r2}, {r3})")
    print(f"Uniform Lozinskii bound mu_inf(P J^[2] P^-1) <= {max_row_sum} < 0")
    return vol, vol


lo, hi = verify_box()
print(json.dumps({"interval": [str(lo), str(hi)]}))

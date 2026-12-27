"""Certified upper bound on Klarner's constant: lambda <= 452349923/100000000 = 4.52349923
(https://lefttosolve.com/biology/p/klarner-constant-lattice-animals).

Uses the 17-variable monotone corner-neighbourhood convolution inequality system of
Vuong Bui, "A convolutional approach to bounding the number of polyominoes"
(arXiv:2511.00461v2, Section 4, Lemma lem:full; also checked in PR #70 and PR #165).

If for zeta > 0 there exist positive real numbers (C, D, E, F, G, H, P, Q, R, S, T, U, V, W, X, Y, Z)
satisfying F(v, zeta) <= v componentwise on all 17 inequalities, then the monotone fixed-point
iteration remains bounded by v and all 17 generating functions converge at zeta, proving
    lambda <= 1 / zeta.

All checks use exact rational arithmetic (fractions.Fraction) with zero floating-point
operations. The lower endpoint 4.00253 is the published Barequet-Rote-Shalah (2015/2016)
lower bound (quoted, not recomputed here).
"""
import json
from fractions import Fraction

CLAIM_LO = "4.00253"
CLAIM_HI_NUM = 452349923
CLAIM_HI_DEN = 100000000
CLAIM_HI = f"{CLAIM_HI_NUM}/{CLAIM_HI_DEN}"

ZETA = Fraction(CLAIM_HI_DEN, CLAIM_HI_NUM)
DEN = 10**14

CERT_INT = {
    "C": 34818473110392,
    "D": 43102491351427,
    "E": 57501336304617,
    "F": 160107250497833,
    "G": 94974086439227,
    "H": 73937361947396,
    "P": 65133164058531,
    "Q": 37472750134574,
    "R": 23904928433348,
    "S": 30834870595948,
    "T": 29016799404314,
    "U": 50491113634214,
    "V": 12379201266341,
    "W": 10148130506060,
    "X": 16637598137961,
    "Y": 13756797927280,
    "Z": 11320484708854,
}


def verify():
    v = {k: Fraction(val, DEN) for k, val in CERT_INT.items()}
    assert len(v) == 17
    assert all(val > 0 for val in v.values())

    C, D, E, F, G, H = v["C"], v["D"], v["E"], v["F"], v["G"], v["H"]
    P, Q, R, S, T, U = v["P"], v["Q"], v["R"], v["S"], v["T"], v["U"]
    V, W, X, Y, Z = v["V"], v["W"], v["X"], v["Y"], v["Z"]
    z = ZETA
    z2 = z * z

    rhs = {
        "C": z + z * E,
        "D": z + z * G,
        "E": z + z * F,
        "F": G + P,
        "G": E + Q,
        "H": D + S,
        "P": E * H + Q * D + X * R + V * Y + U * Y * Z,
        "Q": z * G + z * G * E + z2 * (U + T * G + R * U),
        "R": Y + W,
        "S": z * G + z * E * E + z2 * T + z2 * X * G + z2 * Y * U,
        "T": X + V,
        "U": D * H + S * D + Y * R + W * Y + U * Z * Z,
        "V": z * S + z2 * (G * G + T * E + R * T),
        "W": z * S + z2 * (E * G + X * E + Y * T),
        "X": z * D + z2 * (G + U),
        "Y": z * C + z2 * (G + T),
        "Z": z * C + z2 * (E + X),
    }

    min_slack = None
    min_var = None
    for name in sorted(rhs):
        slack = v[name] - rhs[name]
        assert slack > 0, f"Inequality failed for {name}: slack={slack}"
        if min_slack is None or slack < min_slack:
            min_slack = slack
            min_var = name

    upper = Fraction(1, 1) / ZETA
    assert upper == Fraction(CLAIM_HI_NUM, CLAIM_HI_DEN)
    assert upper < Fraction(45235, 10000)

    print(
        f"Certified 17-variable Bui (2026) upper bound: lambda <= {CLAIM_HI} "
        f"(~ {float(upper):.10f}), min_slack = {float(min_slack):.3e} at {min_var}, "
        f"exact arithmetic only (0 floats in checks)."
    )
    print(json.dumps({"interval": [CLAIM_LO, CLAIM_HI]}))


if __name__ == "__main__":
    verify()

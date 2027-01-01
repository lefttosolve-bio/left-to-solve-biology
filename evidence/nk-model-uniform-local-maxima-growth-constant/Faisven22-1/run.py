"""Exact rational Collatz-Wielandt certification of the K=2 uniform NK-model growth constant lambda_2.

Pure Python exact rational arithmetic (fractions.Fraction + math + json only; zero floating-point
arithmetic anywhere in the verification).
"""

import json
import math
from fractions import Fraction

DEG = 10
SCALE = 10000000000

# Certified rational enclosure [LO, HI] of width 1e-8 (100x tighter than the 1e-6 main target):
LO_STR = "0.622436048"
HI_STR = "0.622436058"
LO = Fraction(622436048, 10**9)
HI = Fraction(622436058, 10**9)

# Monomial coefficients [a, b, num] representing num / SCALE * x^a * y^b
# on T_- = {(x, y) in [0, 1]^2 : x + y <= 1} and T_+ = {(x, y) in [0, 1]^2 : x + y >= 1}.
HM_COEFFS = [[0, 0, 1455470758], [0, 1, 7429952691], [0, 2, 15013990665], [0, 3, 14226403419], [0, 4, -1788802946], [0, 5, -7851807248], [0, 6, -353268367], [0, 7, 2716551684], [0, 8, -743420406], [0, 9, -69203050], [0, 10, 38605227], [1, 0, 5335097041], [1, 1, 21740157917], [1, 2, 32618537829], [1, 3, -6038420089], [1, 4, -23195786905], [1, 5, -1436816857], [1, 6, 8346191779], [1, 7, -2040877793], [1, 8, -415612752], [1, 9, 163134645], [2, 0, 6879104902], [2, 1, 20763753716], [2, 2, -16815304588], [2, 3, -23059608584], [2, 4, 589754875], [2, 5, 8830300627], [2, 6, -2147114902], [2, 7, -723970191], [2, 8, 255232362], [3, 0, 3285080368], [3, 1, -18376240132], [3, 2, -8422420184], [3, 3, 3925840130], [3, 4, 3609692771], [3, 5, -1126489048], [3, 6, -637906332], [3, 7, 228447738], [4, 0, -6039890655], [4, 1, 1883006790], [4, 2, 1918696956], [4, 3, 487373749], [4, 4, -637861307], [4, 5, -314048105], [4, 6, 174108635], [5, 0, 1785724552], [5, 1, 211622422], [5, 2, -157115509], [5, 3, -657576340], [5, 4, 32963092], [5, 5, 126284581], [6, 0, 15494550], [6, 1, -188150452], [6, 2, -416718930], [6, 3, 221265257], [6, 4, 46809897], [7, 0, -144736049], [7, 1, -110100646], [7, 2, 209582434], [7, 3, -18023602], [8, 0, 3541982], [8, 1, 89893291], [8, 2, -31947411], [9, 0, 16846610], [9, 1, -16958558], [10, 0, -3420511]]
HP_COEFFS = [[0, 0, 10000000000], [0, 1, -20256274659], [0, 2, 39253165220], [0, 3, 21559863385], [0, 4, -18500305538], [0, 5, -8341234454], [0, 6, 6270375671], [0, 7, 1581679617], [0, 8, -2013095454], [0, 9, 579478921], [0, 10, -59180284], [1, 0, -31155126914], [1, 1, 107270022722], [1, 2, -71140943], [1, 3, -50224813338], [1, 4, -3501652978], [1, 5, 13775553897], [1, 6, 2708702349], [1, 7, -5254281676], [1, 8, 1722804910], [1, 9, -194465898], [2, 0, 67482608956], [2, 1, -69962683823], [2, 2, -25872707806], [2, 3, 17320683268], [2, 4, 7456681559], [2, 5, 2119893887], [2, 6, -5968035540], [2, 7, 2282159784], [2, 8, -286479262], [3, 0, -45129178364], [3, 1, 17759826449], [3, 2, 10160597848], [3, 3, 1057580833], [3, 4, 1582300600], [3, 5, -4723609995], [3, 6, 2054875969], [3, 7, -276524228], [4, 0, 12355201106], [4, 1, -2338592570], [4, 2, 1864724101], [4, 3, 27168095], [4, 4, -3049027841], [4, 5, 1671622620], [4, 6, -253053717], [5, 0, -1064212649], [5, 1, 1835154952], [5, 2, -1619790907], [5, 3, -1098932516], [5, 4, 1154163032], [5, 5, -225217997], [6, 0, 340569429], [6, 1, -1113817895], [6, 2, 92455685], [6, 3, 523418108], [6, 4, -157321159], [7, 0, -309573526], [7, 1, 224644816], [7, 2, 137777359], [7, 3, -77229861], [8, 0, 66147380], [8, 1, 17117047], [8, 2, -27814998], [9, 0, 3485067], [9, 1, -8458992], [10, 0, -1606936]]

# Exact cubic pieces of the Irwin-Hall(3) CDF F_3(s) = P(U1 + U2 + U3 <= s):
#   s in [0, 1]: s^3 / 6
#   s in [1, 2]: (-2*s^3 + 9*s^2 - 9*s + 3) / 6
#   s in [2, 3]: 1 - (3 - s)^3 / 6 = -7/2 + 9/2*s - 3/2*s^2 + 1/6*s^3
F3_PIECES = {
    1: [Fraction(0), Fraction(0), Fraction(0), Fraction(1, 6)],
    2: [Fraction(1, 2), Fraction(-3, 2), Fraction(3, 2), Fraction(-1, 3)],
    3: [Fraction(-7, 2), Fraction(9, 2), Fraction(-3, 2), Fraction(1, 6)],
}


def poly_add(A, B, sign=1):
    out = dict(A)
    for k, v in B.items():
        nv = out.get(k, Fraction(0)) + sign * v
        if nv:
            out[k] = nv
        elif k in out:
            del out[k]
    return out


def poly_scale(A, scalar):
    if scalar == 0:
        return {}
    return {k: v * scalar for k, v in A.items() if v}


def poly_mul(A, B):
    out = {}
    for (i1, j1), v1 in A.items():
        for (i2, j2), v2 in B.items():
            k = (i1 + i2, j1 + j2)
            out[k] = out.get(k, Fraction(0)) + v1 * v2
    return {k: v for k, v in out.items() if v}


def lin_pow(c0, cx, cy, n):
    res = {(0, 0): Fraction(1)}
    for _ in range(n):
        nxt = {}
        for (i, j), v in res.items():
            if c0:
                nxt[(i, j)] = nxt.get((i, j), Fraction(0)) + v * c0
            if cx:
                nxt[(i + 1, j)] = nxt.get((i + 1, j), Fraction(0)) + v * cx
            if cy:
                nxt[(i, j + 1)] = nxt.get((i, j + 1), Fraction(0)) + v * cy
        res = {k: v for k, v in nxt.items() if v}
    return res


def shift_to_Tplus(P):
    """Reparametrize T_+ onto the standard simplex via x = 1 - u, y = 1 - v."""
    out = {}
    for (a, b), c in P.items():
        for i in range(a + 1):
            ci = math.comb(a, i) * ((-1) ** i)
            for j in range(b + 1):
                cj = math.comb(b, j) * ((-1) ** j)
                k = (i, j)
                out[k] = out.get(k, Fraction(0)) + c * ci * cj
    return {k: v for k, v in out.items() if v}


def eval_affine_poly(P, V0, V1, V2):
    """Compose P(u, v) with the affine map (s, t) -> V0*s + V1*t + V2*(1 - s - t)."""
    du0, du1, du2 = V2[0], V0[0] - V2[0], V1[0] - V2[0]
    dv0, dv1, dv2 = V2[1], V0[1] - V2[1], V1[1] - V2[1]
    deg = max((a + b for a, b in P), default=0)
    upows = [lin_pow(du0, du1, du2, a) for a in range(deg + 1)]
    vpows = [lin_pow(dv0, dv1, dv2, b) for b in range(deg + 1)]
    out = {}
    for (a, b), c in P.items():
        prod = poly_mul(upows[a], vpows[b])
        for k, v in prod.items():
            out[k] = out.get(k, Fraction(0)) + c * v
    return {k: v for k, v in out.items() if v}


def to_bernstein(P, D, fact):
    """Convert P(u, v) of total degree <= D into barycentric Bernstein coefficients on the standard simplex."""
    B = []
    for i in range(D + 1):
        for j in range(D + 1 - i):
            tot = Fraction(0)
            for (a, b), c in P.items():
                if a <= i and b <= j:
                    num = fact[D - a - b] * fact[i] * fact[j]
                    den = fact[D] * fact[i - a] * fact[j - b]
                    tot += c * Fraction(num, den)
            B.append(tot)
    return B


def certify_nonneg(P, D, fact, strict=False, max_depth=4):
    """Certify P(u, v) >= 0 (or > 0 if strict) on {u >= 0, v >= 0, u + v <= 1} via exact Bernstein subdivision."""
    stack = [((Fraction(1), Fraction(0)), (Fraction(0), Fraction(1)), (Fraction(0), Fraction(0)), 0)]
    leaves = 0
    global_min = None
    while stack:
        V0, V1, V2, depth = stack.pop()
        Psub = P if depth == 0 else eval_affine_poly(P, V0, V1, V2)
        B = to_bernstein(Psub, D, fact)
        mn = min(B)
        ok = (mn > 0) if strict else (mn >= 0)
        if ok:
            leaves += 1
            if global_min is None or mn < global_min:
                global_min = mn
        else:
            if depth >= max_depth:
                raise AssertionError(f"Certification failed at depth {depth}: min Bernstein coeff = {mn}")
            M01 = ((V0[0] + V1[0]) / 2, (V0[1] + V1[1]) / 2)
            M12 = ((V1[0] + V2[0]) / 2, (V1[1] + V2[1]) / 2)
            M20 = ((V2[0] + V0[0]) / 2, (V2[1] + V0[1]) / 2)
            stack.append((V0, M01, M20, depth + 1))
            stack.append((M01, V1, M12, depth + 1))
            stack.append((M20, M12, V2, depth + 1))
            stack.append((M12, M20, M01, depth + 1))
    return leaves, global_min


def main():
    # Verify continuity of F_3 at knot points
    def eval_f3(pid, s):
        return sum(c * (s ** r) for r, c in enumerate(F3_PIECES[pid]))

    assert eval_f3(1, Fraction(0)) == 0
    assert eval_f3(1, Fraction(1)) == Fraction(1, 6) == eval_f3(2, Fraction(1))
    assert eval_f3(2, Fraction(2)) == Fraction(5, 6) == eval_f3(3, Fraction(2))
    assert eval_f3(3, Fraction(3)) == 1

    hm = {(a, b): Fraction(v, SCALE) for a, b, v in HM_COEFFS if v}
    hp = {(a, b): Fraction(v, SCALE) for a, b, v in HP_COEFFS if v}

    # Exact symbolic integration of (T_2 h)(x, y) = int_0^1 F_3(x + y + z) h(y, z) dz
    maxp = DEG + 5
    P_xy = [lin_pow(0, 1, 1, n) for n in range(5)]
    P_1mxy = [lin_pow(1, -1, -1, n) for n in range(maxp)]
    P_2mxy = [lin_pow(2, -1, -1, n) for n in range(maxp)]
    P_1my = [lin_pow(1, 0, -1, n) for n in range(maxp)]
    P_1 = [{(0, 0): Fraction(1)} for _ in range(maxp)]
    P_0 = [{(0, 0): Fraction(1)}] + [{} for _ in range(maxp - 1)]

    def integrate_term(out, coef, a, b, f_pid, plo_arr, phi_arr):
        fc = F3_PIECES[f_pid]
        for r in range(4):
            cr = fc[r]
            if not cr:
                continue
            for t in range(r + 1):
                deg_z = b + t + 1
                factor = coef * cr * math.comb(r, t) / deg_z
                diff = poly_add(phi_arr[deg_z], plo_arr[deg_z], -1)
                prod = poly_mul(P_xy[r - t], diff)
                for (i, j), v in prod.items():
                    k = (i, j + a)
                    out[k] = out.get(k, Fraction(0)) + factor * v

    qm = {}
    qp = {}
    for (a, b), c in hm.items():
        integrate_term(qm, c, a, b, 1, P_0, P_1mxy)
        integrate_term(qm, c, a, b, 2, P_1mxy, P_1my)
        integrate_term(qp, c, a, b, 2, P_0, P_1my)
    for (a, b), c in hp.items():
        integrate_term(qm, c, a, b, 2, P_1my, P_1)
        integrate_term(qp, c, a, b, 2, P_1my, P_2mxy)
        integrate_term(qp, c, a, b, 3, P_2mxy, P_1)

    qm = {k: v for k, v in qm.items() if v}
    qp = {k: v for k, v in qp.items() if v}

    hp_T = shift_to_Tplus(hp)
    qp_T = shift_to_Tplus(qp)

    D = DEG + 4
    fact = [math.factorial(n) for n in range(D + 1)]

    # 1. Certify strict positivity h_- > 0 on T_- and h_+ > 0 on T_+
    leaves_hm, min_hm = certify_nonneg(hm, DEG, fact, strict=True, max_depth=2)
    leaves_hp, min_hp = certify_nonneg(hp_T, DEG, fact, strict=True, max_depth=2)
    assert min_hm > 0 and min_hp > 0

    # 2. Certify Collatz-Wielandt inequalities LO * h <= T_2 h <= HI * h on T_- and T_+
    l_lo_m, _ = certify_nonneg(poly_add(qm, poly_scale(hm, LO), -1), D, fact, strict=False, max_depth=4)
    l_hi_m, _ = certify_nonneg(poly_add(poly_scale(hm, HI), qm, -1), D, fact, strict=False, max_depth=4)
    l_lo_p, _ = certify_nonneg(poly_add(qp_T, poly_scale(hp_T, LO), -1), D, fact, strict=False, max_depth=4)
    l_hi_p, _ = certify_nonneg(poly_add(poly_scale(hp_T, HI), qp_T, -1), D, fact, strict=False, max_depth=4)

    result = {
        "constant": "lambda_2 (K=2 uniform NK-model local maxima growth constant)",
        "interval": [LO_STR, HI_STR],
        "width": str(HI - LO),
        "strict_positivity_leaves": {"T_minus": leaves_hm, "T_plus": leaves_hp},
        "collatz_wielandt_leaves": {
            "T_minus_lower": l_lo_m,
            "T_minus_upper": l_hi_m,
            "T_plus_lower": l_lo_p,
            "T_plus_upper": l_hi_p,
        },
    }
    print(json.dumps(result))


if __name__ == "__main__":
    main()

import json
from fractions import Fraction
import mpmath as mp

# Exact rational parameters for the cubic Kolmogorov system in (u, v) = (x - 1, y - 1):
#   du/dt = (1 + u) * (f10*u - v + f20*u^2 + u*v + f02*v^2)
#   dv/dt = (1 + v) * (u + g11*u*v + v^2)
F10 = Fraction(-813304, 3588258816429679)
F20 = Fraction(-651402471126329, 500000000000000)
F02 = Fraction(-434397094632239, 625000000000000)
G11 = Fraction(-798704631553119, 200000000000000)


def build_mass_action_network():
    """Expand the cubic Kolmogorov ODE in (x, y) into an explicit trimolecular (M_3) mass-action network."""
    # Expand P(x, y) = (f10*(x-1) - (y-1) + f20*(x-1)^2 + (x-1)*(y-1) + f02*(y-1)^2)
    # and multiply by x to get dx/dt = sum c_{a,b} x^a y^b.
    # (x-1)^2 = x^2 - 2x + 1
    # (x-1)(y-1) = xy - x - y + 1
    # (y-1)^2 = y^2 - 2y + 1
    p_coeffs = {
        (0, 0): -F10 + 1 + F20 + 1 + F02,
        (1, 0): F10 - 2 * F20 - 1,
        (0, 1): -1 - 1 - 2 * F02,
        (2, 0): F20,
        (1, 1): Fraction(1, 1),
        (0, 2): F02,
    }
    dx_coeffs = {(a + 1, b): c for (a, b), c in p_coeffs.items() if c != 0}

    # Expand Q(x, y) = ((x-1) + g11*(x-1)*(y-1) + (y-1)^2)
    # and multiply by y to get dy/dt = sum d_{a,b} x^a y^b.
    q_coeffs = {
        (0, 0): -1 + G11 + 1,
        (1, 0): Fraction(1, 1) - G11,
        (0, 1): -G11 - 2,
        (1, 1): G11,
        (0, 2): Fraction(1, 1),
    }
    dy_coeffs = {(a, b + 1): d for (a, b), d in q_coeffs.items() if d != 0}

    reactions = []
    for (a, b), c in sorted(dx_coeffs.items()):
        assert a + b <= 3, f"Order > 3 in dx: {(a, b)}"
        if c > 0:
            reactions.append((a, b, a + 1, b, c))
        else:
            assert a >= 1, f"Negative coeff without reactant X: {(a, b)}"
            reactions.append((a, b, a - 1, b, -c))

    for (a, b), d in sorted(dy_coeffs.items()):
        assert a + b <= 3, f"Order > 3 in dy: {(a, b)}"
        if d > 0:
            reactions.append((a, b, a, b + 1, d))
        else:
            assert b >= 1, f"Negative coeff without reactant Y: {(a, b)}"
            reactions.append((a, b, a, b - 1, -d))

    return reactions, dx_coeffs, dy_coeffs


def verify_mass_action_identity(reactions, dx_coeffs, dy_coeffs):
    """Verify that the mass-action ODE matches dx_coeffs and dy_coeffs identically."""
    rec_dx = {}
    rec_dy = {}
    for ax, ay, px, py, k in reactions:
        assert k > 0
        assert ax >= 0 and ay >= 0 and px >= 0 and py >= 0
        assert ax + ay <= 3
        if px != ax:
            rec_dx[(ax, ay)] = rec_dx.get((ax, ay), Fraction(0)) + k * (px - ax)
        if py != ay:
            rec_dy[(ax, ay)] = rec_dy.get((ax, ay), Fraction(0)) + k * (py - ay)
    assert {k: v for k, v in rec_dx.items() if v != 0} == dx_coeffs
    assert {k: v for k, v in rec_dy.items() if v != 0} == dy_coeffs


def poly_mul(a, b, deg, iv):
    res = [iv.mpf(0)] * (deg + 1)
    for i in range(deg + 1):
        ai = a[i]
        if ai == 0:
            continue
        for j in range(deg + 1 - i):
            res[i + j] += ai * b[j]
    return res


def poly_div(a, b, deg, iv):
    res = [iv.mpf(0)] * (deg + 1)
    inv0 = 1 / b[0]
    for k in range(deg + 1):
        s = a[k]
        for j in range(1, k + 1):
            s -= b[j] * res[k - j]
        res[k] = s * inv0
    return res


def trig_series(theta0, deg, iv):
    c = [iv.mpf(0)] * (deg + 1)
    s = [iv.mpf(0)] * (deg + 1)
    c[0] = iv.cos(theta0)
    s[0] = iv.sin(theta0)
    for k in range(1, deg + 1):
        c[k] = -s[k - 1] / k
        s[k] = c[k - 1] / k
    return c, s


def eval_f_scalar(th, r, params_iv, iv):
    f10, f20, f02, g11 = params_iv
    c = iv.cos(th)
    s = iv.sin(th)
    u = r * c
    v = r * s
    up_r = (1 + u) * (f10 * c - s + r * (f20 * c * c + c * s + f02 * s * s))
    vp_r = (1 + v) * (c + r * (g11 * c * s + s * s))
    rdot_r = c * up_r + s * vp_r
    tdot = c * vp_r - s * up_r
    assert float(tdot.a) > 0, f"tdot not strictly positive: {tdot}"
    return r * rdot_r / tdot, tdot


def taylor_coeffs(theta0, r0, K, params_iv, iv, use_dual=False):
    f10, f20, f02, g11 = params_iv
    c, s = trig_series(theta0, K - 1, iv)
    c2 = poly_mul(c, c, K - 1, iv)
    cs = poly_mul(c, s, K - 1, iv)
    s2 = poly_mul(s, s, K - 1, iv)
    q1 = [f20 * c2[k] + cs[k] + f02 * s2[k] for k in range(K)]
    q2 = [g11 * cs[k] + s2[k] for k in range(K)]
    l1 = [f10 * c[k] - s[k] for k in range(K)]

    r = [iv.mpf(0)] * (K + 1)
    r[0] = r0
    if use_dual:
        dr = [iv.mpf(0)] * (K + 1)
        dr[0] = iv.mpf(1)

    for k in range(K):
        rk = r[: k + 1]
        ck = c[: k + 1]
        sk = s[: k + 1]
        u = poly_mul(rk, ck, k, iv)
        v = poly_mul(rk, sk, k, iv)
        one_u = list(u)
        one_u[0] += 1
        one_v = list(v)
        one_v[0] += 1
        rq1 = poly_mul(rk, q1[: k + 1], k, iv)
        rq2 = poly_mul(rk, q2[: k + 1], k, iv)
        p1 = [l1[i] + rq1[i] for i in range(k + 1)]
        p2 = [ck[i] + rq2[i] for i in range(k + 1)]
        up_r = poly_mul(one_u, p1, k, iv)
        vp_r = poly_mul(one_v, p2, k, iv)
        rdot_r_arr = [iv.mpf(0)] * (k + 1)
        tdot_arr = [iv.mpf(0)] * (k + 1)
        for j in range(k + 1):
            sr = iv.mpf(0)
            st = iv.mpf(0)
            for i in range(j + 1):
                sr += ck[i] * up_r[j - i] + sk[i] * vp_r[j - i]
                st += ck[i] * vp_r[j - i] - sk[i] * up_r[j - i]
            rdot_r_arr[j] = sr
            tdot_arr[j] = st
        num = poly_mul(rk, rdot_r_arr, k, iv)
        fk = poly_div(num, tdot_arr, k, iv)
        r[k + 1] = fk[k] / (k + 1)

        if use_dual:
            drk = dr[: k + 1]
            du = poly_mul(drk, ck, k, iv)
            dv = poly_mul(drk, sk, k, iv)
            drq1 = poly_mul(drk, q1[: k + 1], k, iv)
            drq2 = poly_mul(drk, q2[: k + 1], k, iv)
            t1 = poly_mul(du, p1, k, iv)
            t2 = poly_mul(one_u, drq1, k, iv)
            dup_r = [t1[i] + t2[i] for i in range(k + 1)]
            t3 = poly_mul(dv, p2, k, iv)
            t4 = poly_mul(one_v, drq2, k, iv)
            dvp_r = [t3[i] + t4[i] for i in range(k + 1)]
            drdot_r = [iv.mpf(0)] * (k + 1)
            dtdot = [iv.mpf(0)] * (k + 1)
            for j in range(k + 1):
                sr = iv.mpf(0)
                st = iv.mpf(0)
                for i in range(j + 1):
                    sr += ck[i] * dup_r[j - i] + sk[i] * dvp_r[j - i]
                    st += ck[i] * dvp_r[j - i] - sk[i] * dup_r[j - i]
                drdot_r[j] = sr
                dtdot[j] = st
            a1 = poly_mul(drk, rdot_r_arr, k, iv)
            a2 = poly_mul(rk, drdot_r, k, iv)
            dnum = [a1[i] + a2[i] for i in range(k + 1)]
            fk_dtdot = poly_mul(fk, dtdot, k, iv)
            diff_num = [dnum[i] - fk_dtdot[i] for i in range(k + 1)]
            dfk = poly_div(diff_num, tdot_arr, k, iv)
            dr[k + 1] = dfk[k] / (k + 1)

    return (r, dr) if use_dual else r


def integrate_poincare_iv(r0_frac, params_iv, iv, N_steps=80, K=12):
    r0 = iv.mpf(r0_frac.numerator) / iv.mpf(r0_frac.denominator)
    R = r0
    max_r = r0
    min_r = r0
    for step in range(N_steps):
        th_lo = (2 * iv.pi * step) / N_steps
        th_hi = (2 * iv.pi * (step + 1)) / N_steps
        th_j = th_lo
        h_step = th_hi - th_lo
        th_box = iv.mpf([th_j.a, th_hi.b])
        h_iv = iv.mpf([0, h_step.b])

        f_coarse, _ = eval_f_scalar(th_box, R, params_iv, iv)
        delta = 2 * h_step.b * abs(f_coarse) + iv.mpf("1e-18")
        R_tilde = iv.mpf([R.a - delta.b, R.b + delta.b])
        for _ in range(5):
            f_tilde, _ = eval_f_scalar(th_box, R_tilde, params_iv, iv)
            R_next_check = R + h_iv * f_tilde
            if float(R_next_check.a) >= float(R_tilde.a) and float(R_next_check.b) <= float(R_tilde.b):
                R_tilde = R_next_check
                break
            R_tilde = iv.mpf([R_next_check.a - iv.mpf("1e-16"), R_next_check.b + iv.mpf("1e-16")])
        else:
            raise RuntimeError(f"Picard enclosure failed at step {step}")

        if float(R_tilde.b) > float(max_r.b):
            max_r = R_tilde
        if float(R_tilde.a) < float(min_r.a):
            min_r = R_tilde

        m_val = (R.a + R.b) / 2
        m = iv.mpf([m_val, m_val])
        r_mid = taylor_coeffs(th_j, m, K - 1, params_iv, iv, use_dual=False)
        T_mid = iv.mpf(0)
        h_pow = iv.mpf(1)
        for k in range(K):
            T_mid += r_mid[k] * h_pow
            h_pow *= h_step

        _, dr_R = taylor_coeffs(th_j, R, K - 1, params_iv, iv, use_dual=True)
        D_R = iv.mpf(0)
        h_pow = iv.mpf(1)
        for k in range(K):
            D_R += dr_R[k] * h_pow
            h_pow *= h_step

        r_rem = taylor_coeffs(th_box, R_tilde, K, params_iv, iv, use_dual=False)
        rem = r_rem[K] * (h_step ** K)

        R = T_mid + D_R * (R - m) + rem
    return R - r0, min_r, max_r


def verify_global_annulus(params_iv, iv, r_max_frac, n_theta=64, n_r=16):
    """Verify dtheta/dt > 0 on the entire disk [0, 2*pi] x [0, r_max] so P(r) is smooth and monotone."""
    r_max = iv.mpf(r_max_frac.numerator) / iv.mpf(r_max_frac.denominator)
    for i in range(n_theta):
        th_box = iv.mpf([(2 * iv.pi * i / n_theta).a, (2 * iv.pi * (i + 1) / n_theta).b])
        for j in range(n_r):
            r_box = iv.mpf([(r_max * j / n_r).a, (r_max * (j + 1) / n_r).b])
            _, tdot = eval_f_scalar(th_box, r_box, params_iv, iv)
            assert float(tdot.a) > 0, f"tdot <= 0 at box ({i}, {j}): {tdot}"


def main():
    reactions, dx_coeffs, dy_coeffs = build_mass_action_network()
    verify_mass_action_identity(reactions, dx_coeffs, dy_coeffs)

    iv = mp.iv
    iv.dps = 45
    params_iv = tuple(iv.mpf(fr.numerator) / iv.mpf(fr.denominator) for fr in (F10, F20, F02, G11))

    # 1. Verify dtheta/dt > 0 on all of [0, 2*pi] x [0, 0.35], ensuring P(r) is well-defined and
    #    any orbit with r <= 0.35 stays strictly inside (0, 2)^2 subset R^2_{>0}.
    verify_global_annulus(params_iv, iv, Fraction(35, 100))

    # 2. Enclose P(r_k) - r_k at 5 radii with alternating signs (-, +, -, +, -)
    radii = [
        Fraction(15, 1000),
        Fraction(35, 1000),
        Fraction(65, 1000),
        Fraction(105, 1000),
        Fraction(160, 1000),
    ]
    expected_signs = [-1, +1, -1, +1, -1]
    sign_changes = 0
    prev_sign = None

    for r_f, exp_s in zip(radii, expected_signs):
        diff, min_r, max_r = integrate_poincare_iv(r_f, params_iv, iv, N_steps=80, K=12)
        assert float(min_r.a) > 0, f"Trajectory reached r <= 0: {min_r}"
        assert float(max_r.b) < 0.35, f"Trajectory exceeded annulus r < 0.35: {max_r}"
        if exp_s < 0:
            assert float(diff.b) < 0, f"Expected negative P(r)-r at {r_f}, got {diff}"
        else:
            assert float(diff.a) > 0, f"Expected positive P(r)-r at {r_f}, got {diff}"
        if prev_sign is not None and prev_sign != exp_s:
            sign_changes += 1
        prev_sign = exp_s

    assert sign_changes == 4
    print(json.dumps({"interval": [str(sign_changes), str(sign_changes)]}))


if __name__ == "__main__":
    main()

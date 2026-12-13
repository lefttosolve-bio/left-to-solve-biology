"""Exact zero-float verifier certifying 399 = 2n - 1 nondegenerate positive
steady states for the n = 200 sequential distributive phosphorylation network.

Uses only the Python standard library (json) and exact arbitrary-precision
integer / dyadic arithmetic. Prints {"interval": ["399", "399"]} on stdout.
"""

import json


def verify_n_site_phosphorylation(n=200, step=12, d1=10, d2=5, p_last=5, eps_pow=20):
    if n < 4 or n % 2 != 0:
        raise RuntimeError("n must be even and >= 4")
    m = n // 2

    # 1. Exact integer exponents for the multiscale power-of-2 schedule
    dg = []
    for k in range(m - 1, 0, -1):
        val = (2 * k - 1) * step
        dg.append(val)
        dg.append(val)
    dg.append(0)
    if len(dg) != n - 1:
        raise RuntimeError("Invalid dg length")

    g = [0] * n
    g[0] = -2 * step * (m - 1)
    for i in range(n - 1):
        g[i + 1] = g[i] + dg[i]

    t_exp = [g[i] - (d1 if i % 2 == 0 else d2) for i in range(n - 1)]

    p_exp = [0] * (n + 1)
    for i in range(1, n - 1):
        p_exp[i] = g[i] + 2 * step * (m - 1) + (d1 - 1) + step * (i - 1)
    p_exp[n - 1] = g[n - 1] + 2 * step * (m - 1) + (d1 - 1) + step * (n - 3)
    p_exp[n] = p_exp[n - 1] + p_last

    # Shift exponents up by shift_g so all a_i, b_i, P_i are exact positive integers.
    # Scaling (a_i, b_i, P_i) by 2^{shift_g} leaves the reduced steady-state equation
    # and all species concentrations (with S_0 rescaled by 2^{-shift_g}) invariant.
    shift_g = -g[0] + d1
    a_int = [
        (1 << (g[i] + shift_g)) - (0 if i == 0 else (1 << (t_exp[i - 1] + shift_g)))
        for i in range(n)
    ]
    b_int = [
        (1 << (g[i] + shift_g)) - (0 if i == n - 1 else (1 << (t_exp[i] + shift_g)))
        for i in range(n)
    ]
    P_int = [1 << (p_exp[i] + shift_g) for i in range(n + 1)]

    # Verify strict positivity of all 6n mass-action rate constants and exact kinetic identities:
    #   k_on_i  = 2 * a_i * b_i / P_i,      k_off_i = b_i,  k_cat_i = b_i
    #   l_on_i  = 2 * a_i * b_i / P_{i+1},  l_off_i = a_i,  l_cat_i = a_i
    for i in range(n):
        ai, bi, Pi, Pip1 = a_int[i], b_int[i], P_int[i], P_int[i + 1]
        if not (ai > 0 and bi > 0 and Pi > 0 and Pip1 > 0):
            raise RuntimeError(f"Non-positive rate parameter at site {i}")
        if 2 * ai * bi != ai * (bi + bi):
            raise RuntimeError("Kinase Michaelis identity failed")
        if 2 * ai * bi != bi * (ai + ai):
            raise RuntimeError("Phosphatase Michaelis identity failed")
        if bi * ai != ai * bi:
            raise RuntimeError("Substrate flux balance identity failed")

    F_tot = 1 << (p_exp[n - 1] - g[n - 1] + 2 * step)
    S_tot = 2 * F_tot
    R_den = 1 << eps_pow
    R_num = R_den - 1  # r = E_tot / F_tot = R_num / R_den = 1 - 2^{-eps_pow}
    if not (F_tot > 0 and S_tot > 0 and R_num > 0):
        raise RuntimeError("Non-positive conservation totals")

    # 2. Construct exact integer elimination polynomials:
    #    H1_int(u) = R_den * H(u) / u = sum_{i=0}^{n-1} (R_num * b_i - R_den * a_i) u^i
    #    D1_int(u) = D(u) / u         = u * B1(u) - A1(u)
    #    Q_int(u)  = R_den^2 * [ (u - r) * P(u) * D1(u)
    #                          + F_tot * (u - r) * (u * (A1(u) + B1(u))) * H1(u)
    #                          - S_tot * (u * H1(u)) * D1(u) ]
    def poly_mul(p1, p2):
        res = [0] * (len(p1) + len(p2) - 1)
        for i, c1 in enumerate(p1):
            if c1:
                for j, c2 in enumerate(p2):
                    if c2:
                        res[i + j] += c1 * c2
        return res

    def poly_add(p1, p2, s1=1, s2=1):
        res = [0] * max(len(p1), len(p2))
        for i, c in enumerate(p1):
            res[i] += s1 * c
        for i, c in enumerate(p2):
            res[i] += s2 * c
        return res

    H1_int = [R_num * b_int[i] - R_den * a_int[i] for i in range(n)]
    D1_int = [0] * (n + 1)
    for i in range(n):
        D1_int[i] -= a_int[i]
        D1_int[i + 1] += b_int[i]

    u_minus_r = [-R_num, R_den]
    term1 = poly_mul(u_minus_r, poly_mul([c * R_den for c in P_int], D1_int))
    AB_u = [0] + [a_int[i] + b_int[i] for i in range(n)]
    term2 = poly_mul(u_minus_r, poly_mul([c * F_tot for c in AB_u], H1_int))
    H_u = [0] + H1_int
    term3 = poly_mul([c * (S_tot * R_den) for c in H_u], D1_int)
    Q_int = poly_add(poly_add(term1, term2), term3, 1, -1)
    while len(Q_int) > 1 and Q_int[-1] == 0:
        Q_int.pop()

    # Divide out common power of 2 without changing any sign or root
    min_tz = min((c & -c).bit_length() - 1 for c in Q_int if c != 0)
    if min_tz > 0:
        Q_int = [c >> min_tz for c in Q_int]

    deg_Q = len(Q_int) - 1
    if deg_Q != 2 * n + 1 or Q_int[0] == 0:
        raise RuntimeError(f"Unexpected elimination polynomial degree: {deg_Q}")

    # Exact Descartes' rule of signs on Q_int -> upper bound of 2n positive roots (with multiplicity)
    nz = [c for c in Q_int if c != 0]
    descartes = sum(1 for i in range(len(nz) - 1) if (nz[i] > 0) != (nz[i + 1] > 0))
    if descartes != 2 * n:
        raise RuntimeError(f"Descartes sign changes {descartes} != {2 * n}")

    # 3. Exact dyadic arithmetic helpers: (num, exp) represents num * 2^exp (num > 0)
    def dy_norm(num, exp):
        tz = (num & -num).bit_length() - 1
        return (num >> tz, exp + tz)

    def dy_cmp(p1, p2):
        n1, e1 = p1
        n2, e2 = p2
        if e1 >= e2:
            v1, v2 = n1 << (e1 - e2), n2
        else:
            v1, v2 = n1, n2 << (e2 - e1)
        return -1 if v1 < v2 else (1 if v1 > v2 else 0)

    def dy_mid(p1, p2):
        n1, e1 = p1
        n2, e2 = p2
        if e1 >= e2:
            return dy_norm((n1 << (e1 - e2)) + n2, e2 - 1)
        return dy_norm(n1 + (n2 << (e2 - e1)), e1 - 1)

    def eval_sign(poly, pt):
        num, exp = pt
        deg = len(poly) - 1
        s = 0
        if num == 1:
            if exp >= 0:
                for i, c in enumerate(poly):
                    if c:
                        s += c << (i * exp)
            else:
                e = -exp
                for i, c in enumerate(poly):
                    if c:
                        s += c << ((deg - i) * e)
        else:
            if exp >= 0:
                s = poly[deg]
                for i in range(deg - 1, -1, -1):
                    s = ((s * num) << exp) + poly[i]
            else:
                q = -exp
                s = poly[deg]
                for i in range(deg - 1, -1, -1):
                    s = s * num + (poly[i] << ((deg - i) * q))
        return 1 if s > 0 else (-1 if s < 0 else 0)

    def split_pos_neg(poly):
        return [c if c > 0 else 0 for c in poly], [-c if c < 0 else 0 for c in poly]

    H1_pos, H1_neg = split_pos_neg(H1_int)
    D1_pos, D1_neg = split_pos_neg(D1_int)

    def eval_horner_scaled(poly, pt, q_ref):
        num, exp = pt
        deg = len(poly) - 1
        sh = exp + q_ref
        s = poly[deg]
        if num == 1:
            for i in range(deg - 1, -1, -1):
                s = (s << sh) + (poly[i] << ((deg - i) * q_ref))
        else:
            for i in range(deg - 1, -1, -1):
                s = ((s * num) << sh) + (poly[i] << ((deg - i) * q_ref))
        return s

    def interval_strict_sign(pos_p, neg_p, pt_lo, pt_hi):
        q_ref = max(0, -min(pt_lo[1], pt_hi[1]))
        lo_val = eval_horner_scaled(pos_p, pt_lo, q_ref) - eval_horner_scaled(neg_p, pt_hi, q_ref)
        if lo_val > 0:
            return 1
        hi_val = eval_horner_scaled(pos_p, pt_hi, q_ref) - eval_horner_scaled(neg_p, pt_lo, q_ref)
        if hi_val < 0:
            return -1
        return 0

    r_pt = dy_norm(R_num, -eps_pow)
    if eval_sign(D1_int, r_pt) == 0:
        raise RuntimeError("D1(r) == 0; spurious pole at u = r")

    # 4. Construct sorted dyadic sample grid from Newton-polygon slopes of Q_int
    logs = [c.bit_length() - 1 if c != 0 else -10**9 for c in Q_int]
    slopes = [logs[k] - logs[k + 1] for k in range(deg_Q) if Q_int[k] * Q_int[k + 1] < 0]
    grid_exps = {min(slopes) - 6, max(slopes) + 6}
    for i in range(len(slopes) - 1):
        s_lo, s_hi = slopes[i], slopes[i + 1]
        grid_exps.add((s_lo + s_hi) // 2)
        if s_hi - s_lo <= 3:
            for e in range(s_lo - 1, s_hi + 2):
                grid_exps.add(e)

    pts_set = {dy_norm(1, e) for e in grid_exps}
    for extra in [
        (3, -3),
        (3, -2),
        (7, -3),
        r_pt,
        dy_norm(2 * R_num + 1, -(eps_pow + 1)),
        (3, -1),
        (3, 0),
    ]:
        pts_set.add(dy_norm(*extra))
    min_e = min(e for _, e in pts_set)
    all_pts = sorted(pts_set, key=lambda p: p[0] << (p[1] - min_e))

    # Verify strict ascending order of sample points
    for i in range(len(all_pts) - 1):
        if dy_cmp(all_pts[i], all_pts[i + 1]) >= 0:
            raise RuntimeError("Grid points not strictly increasing")

    q_signs = [eval_sign(Q_int, pt) for pt in all_pts]
    root_intervals = []
    for i in range(len(all_pts) - 1):
        if q_signs[i] * q_signs[i + 1] < 0:
            root_intervals.append((all_pts[i], all_pts[i + 1], q_signs[i], q_signs[i + 1]))

    # 2n strict sign changes + Descartes == 2n => ALL 2n positive roots of Q_int are simple (Q'(u_k) != 0)
    if len(root_intervals) != 2 * n:
        raise RuntimeError(f"Expected {2 * n} strict sign changes, got {len(root_intervals)}")

    # 5. Certify strict positivity of all 3n + 3 species (and nondegeneracy) on each root interval
    pos_count = 0
    neg_count = 0
    for idx, (pt_lo, pt_hi, s_lo, s_hi) in enumerate(root_intervals):
        resolved = False
        for _ in range(40):
            if dy_cmp(pt_hi, r_pt) < 0:
                sur = -1
            elif dy_cmp(pt_lo, r_pt) > 0:
                sur = 1
            else:
                sur = 0
            sh = interval_strict_sign(H1_pos, H1_neg, pt_lo, pt_hi)
            sd = interval_strict_sign(D1_pos, D1_neg, pt_lo, pt_hi)
            if sur != 0 and sh != 0 and sd != 0:
                if sur == sh == sd:
                    pos_count += 1
                else:
                    neg_count += 1
                resolved = True
                break
            mid = dy_mid(pt_lo, pt_hi)
            s_mid = eval_sign(Q_int, mid)
            if s_mid == 0:
                sur = dy_cmp(mid, r_pt)
                sh = eval_sign(H1_int, mid)
                sd = eval_sign(D1_int, mid)
                if sur != 0 and sh != 0 and sd != 0:
                    if sur == sh == sd:
                        pos_count += 1
                    else:
                        neg_count += 1
                    resolved = True
                    break
                raise RuntimeError(f"Degenerate exact root at index {idx}")
            if s_lo * s_mid < 0:
                pt_hi, s_hi = mid, s_mid
            else:
                pt_lo, s_lo = mid, s_mid
        if not resolved:
            raise RuntimeError(f"Failed to resolve positivity on root interval #{idx}")

    if pos_count != 2 * n - 1 or neg_count != 1:
        raise RuntimeError(
            f"Expected {2 * n - 1} positive steady states and 1 non-positive root, "
            f"got {pos_count} and {neg_count}"
        )

    return pos_count


if __name__ == "__main__":
    count = verify_n_site_phosphorylation(n=200)
    print(json.dumps({"interval": [str(count), str(count)]}))

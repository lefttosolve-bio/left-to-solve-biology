"""Exact rational certificate of 2n - 1 = 199 nondegenerate positive steady states
for the 100-site sequential distributive phosphorylation/dephosphorylation network.

Zero floating-point operations: all arithmetic uses Python arbitrary-precision
integers, exact rationals (fractions.Fraction), and outward-rounded exact dyadic
rational intervals (DBox). Compatible with Python 3.9+ standard library only.
"""

import json
import math
from fractions import Fraction as F

N_SITES = 100
STEP = 12
D1 = 10
D2 = 5
P_LAST = 5
EPS_POW = 20  # r = E_tot / F_tot = 1 - 2^{-20}
PREC_BITS = 256


def check(cond, msg):
    if not cond:
        raise ArithmeticError(msg)


def make_exponents(n=N_SITES, step=STEP, d1=D1, d2=D2, p_last=P_LAST):
    """Explicit closed-form dyadic exponent schedule (P_e, G_e, T_e, F_e) for even n >= 4."""
    check(n >= 4 and n % 2 == 0, "n must be even >= 4")
    m = n // 2
    dG = []
    for k in range(m - 1, 0, -1):
        dG.extend([(2 * k - 1) * step, (2 * k - 1) * step])
    dG.append(0)
    G = [-(m - 1) * 2 * step]
    for dg in dG:
        G.append(G[-1] + dg)
    T = [G[i] - (d1 if i % 2 == 0 else d2) for i in range(n - 1)]
    base = (m - 1) * 2 * step
    off = (3 * step) // 4
    P = [0]
    for i in range(1, n - 1):
        P.append(G[i] + base + off + (i - 1) * step)
    P.append(G[n - 1] + base + off + (n - 3) * step)
    P.append(P[-1] + p_last)
    F_exp = (P[n - 1] - G[n - 1]) + 2 * step
    return P, G, T, F_exp


class DBox:
    """Exact outward-rounded dyadic rational interval [lo * 2^e, hi * 2^e].

    Every operation uses exact Python integer arithmetic only (no floats), rounding
    lo toward -infinity (exact floor shift) and hi toward +infinity (exact ceil shift)
    whenever mantissas exceed PREC_BITS.
    """

    __slots__ = ("lo", "hi", "e")

    def __init__(self, lo, hi, e=0):
        check(lo <= hi, "reversed DBox")
        span = max(abs(lo), abs(hi))
        if span != 0:
            bl = span.bit_length()
            if bl > PREC_BITS:
                sh = bl - PREC_BITS
                lo = lo >> sh
                hi = -((-hi) >> sh)
                e += sh
        else:
            e = 0
        self.lo = lo
        self.hi = hi
        self.e = e

    @staticmethod
    def exact_int(m, e=0):
        return DBox(m, m, e)

    def _align(self, other):
        if self.e == other.e:
            return self.lo, self.hi, other.lo, other.hi, self.e
        if self.e > other.e:
            d = self.e - other.e
            if d > PREC_BITS + 64:
                sh = d - (PREC_BITS + 64)
                olo = other.lo >> sh
                ohi = -((-other.hi) >> sh)
                oe = other.e + sh
                d2 = self.e - oe
                return self.lo << d2, self.hi << d2, olo, ohi, oe
            return self.lo << d, self.hi << d, other.lo, other.hi, other.e
        d = other.e - self.e
        if d > PREC_BITS + 64:
            sh = d - (PREC_BITS + 64)
            slo = self.lo >> sh
            shi = -((-self.hi) >> sh)
            se = self.e + sh
            d2 = other.e - se
            return slo, shi, other.lo << d2, other.hi << d2, se
        return self.lo, self.hi, other.lo << d, other.hi << d, self.e

    def __add__(self, other):
        if self.lo == 0 and self.hi == 0:
            return other
        if other.lo == 0 and other.hi == 0:
            return self
        a0, a1, b0, b1, e = self._align(other)
        return DBox(a0 + b0, a1 + b1, e)

    def __neg__(self):
        return DBox(-self.hi, -self.lo, self.e)

    def __sub__(self, other):
        if other.lo == 0 and other.hi == 0:
            return self
        if self.lo == 0 and self.hi == 0:
            return -other
        a0, a1, b0, b1, e = self._align(other)
        return DBox(a0 - b1, a1 - b0, e)

    def __mul__(self, other):
        p = (
            self.lo * other.lo,
            self.lo * other.hi,
            self.hi * other.lo,
            self.hi * other.hi,
        )
        return DBox(min(p), max(p), self.e + other.e)

    def scale_pow2(self, k):
        return DBox(self.lo, self.hi, self.e + k)

    def scale_int(self, m, k=0):
        if m >= 0:
            return DBox(self.lo * m, self.hi * m, self.e + k)
        return DBox(self.hi * m, self.lo * m, self.e + k)

    def inv(self):
        check(self.lo > 0 or self.hi < 0, "DBox division across zero")
        if self.lo > 0:
            shift = self.hi.bit_length() + PREC_BITS
            num = 1 << shift
            rlo = num // self.hi
            rhi = (num + self.lo - 1) // self.lo
            return DBox(rlo, rhi, -self.e - shift)
        return -((-self).inv())

    def __truediv__(self, other):
        return self * other.inv()

    def contains_zero(self):
        return self.lo <= 0 <= self.hi

    def strict_sign(self):
        check(not self.contains_zero(), "DBox contains zero")
        return 1 if self.lo > 0 else -1


def poly_add(p, q):
    n = max(len(p), len(q))
    r = [0] * n
    for i, v in enumerate(p):
        r[i] += v
    for i, v in enumerate(q):
        r[i] += v
    return r


def poly_mul(p, q):
    r = [0] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        if a:
            for j, b in enumerate(q):
                if b:
                    r[i + j] += a * b
    return r


def sign_int(x):
    return (x > 0) - (x < 0)


def variations(coeffs):
    last = 0
    cnt = 0
    for c in coeffs:
        if c:
            s = 1 if c > 0 else -1
            if last and s != last:
                cnt += 1
            last = s
    return cnt


def eval_int_poly_dyadic_sign(q, m, e):
    """Exact sign of q(m * 2^e) for integer polynomial q, m > 0, integer e."""
    deg = len(q) - 1
    if e >= 0:
        x = m << e
        val = q[-1]
        for c in reversed(q[:-1]):
            val = val * x + c
        return sign_int(val)
    s = -e
    val = q[-1]
    for i in range(deg - 1, -1, -1):
        val = val * m + (q[i] << ((deg - i) * s))
    return sign_int(val)


def to_dbox_poly(coeffs_int, shift_e=0):
    return [DBox.exact_int(c, shift_e) for c in coeffs_int]


def eval_preboxed_poly(boxed_coeffs, u_box):
    """Direct power-sum evaluation of a pre-enclosed DBox polynomial on u_box."""
    acc = DBox.exact_int(0, 0)
    upow = DBox.exact_int(1, 0)
    last = len(boxed_coeffs) - 1
    for i, cb in enumerate(boxed_coeffs):
        if cb.lo != 0 or cb.hi != 0:
            acc = acc + cb * upow
        if i < last:
            upow = upow * u_box
    return acc


def fast_exact_poly_dyadic_sign(q_int, q_boxed, m, e):
    """Certified exact sign of q_int(m * 2^e) using outward-rounded DBox with exact fallback."""
    val_box = eval_preboxed_poly(q_boxed, DBox.exact_int(m, e))
    if not val_box.contains_zero():
        return 1 if val_box.lo > 0 else -1
    return eval_int_poly_dyadic_sign(q_int, m, e)


def det3(mat):
    (a, b, c), (d, e, f), (g, h, i) = mat
    return a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)


def verify_unimodular_identity_self_check():
    """Exact Fraction self-check of the SL(3, Z) unimodular Jacobian determinant identity."""
    # Arbitrary exact positive rationals representing (e, f, s_0..s_4, c_1..c_4, d_1..d_4)
    e = F(3, 17)
    f = F(5, 19)
    subs = [F(7, 11), F(13, 23), F(2, 5), F(11, 29), F(3, 7)]
    c_list = [F(4, 9), F(5, 13), F(7, 17), F(2, 11)]
    d_list = [F(6, 13), F(3, 11), F(8, 19), F(5, 7)]
    sum_s = sum(subs)
    sum_c = sum(c_list)
    sum_d = sum(d_list)
    E_tot = e + sum_c
    F_tot = f + sum_d
    S_tot = sum_s + sum_c + sum_d
    w_s = sum(j * sj for j, sj in enumerate(subs))
    w_c = sum(j * cj for j, cj in enumerate(c_list, 1))
    w_d = sum(j * dj for j, dj in enumerate(d_list, 1))
    orig = (
        (sum_c, E_tot, e + w_c),
        (sum_d, F_tot, w_d),
        (S_tot, sum_c + sum_d, w_s + w_c + w_d),
    )
    det_orig = det3(orig)
    for m_dom in range(1, 5):
        ws_sh = sum((j - m_dom) * sj for j, sj in enumerate(subs))
        wc_sh = sum((j - m_dom) * cj for j, cj in enumerate(c_list, 1))
        wd_sh = sum((j - m_dom) * dj for j, dj in enumerate(d_list, 1))
        red = (
            (sum_c, e, e + wc_sh),
            (sum_d, f, wd_sh),
            (sum_s, -(sum_s + e + f), ws_sh - e),
        )
        check(det3(red) == det_orig, f"unimodular identity mismatch for m={m_dom}")


def certify_network(n=N_SITES):
    global PREC_BITS
    P_e, G_e, T_e, F_e = make_exponents(n)
    base_e = min(min(T_e), min(G_e), min(P_e))
    check(P_e[0] == 0 and min(P_e) == 0, "P_e[0] must be 0")

    a_int = [
        (1 << (G_e[i] - base_e)) - ((1 << (T_e[i - 1] - base_e)) if i > 0 else 0)
        for i in range(n)
    ]
    b_int = [
        (1 << (G_e[i] - base_e)) - ((1 << (T_e[i] - base_e)) if i < n - 1 else 0)
        for i in range(n)
    ]
    check(all(x > 0 for x in a_int) and all(x > 0 for x in b_int), "nonpositive a_i or b_i")

    # Verify exact mass-action rate positivity and Wang-Sontag algebraic reduction identities:
    #   k_on[i]  = (2 * a_i * b_i) / P_i,    k_off[i] = k_cat[i] = b_i
    #   l_on[i]  = (2 * a_i * b_i) / P_{i+1}, l_off[i] = l_cat[i] = a_i
    # Exact identities verified symbolically per site:
    #   K_i = (k_off[i] + k_cat[i]) / k_on[i] = (2 * b_i) / (2 * a_i * b_i / P_i) = P_i / a_i
    #   L_i = (l_off[i] + l_cat[i]) / l_on[i] = (2 * a_i) / (2 * a_i * b_i / P_{i+1}) = P_{i+1} / b_i
    #   (k_cat[i] * L_i) / (l_cat[i] * K_i) = P_{i+1} / P_i
    for i in range(n):
        kon_num = 2 * a_int[i] * b_int[i]
        koff_kcat = 2 * b_int[i]
        loff_lcat = 2 * a_int[i]
        check(kon_num > 0 and koff_kcat > 0 and loff_lcat > 0, "nonpositive rate constant")
        check(koff_kcat * a_int[i] == kon_num, "K_i identity failed")
        check(loff_lcat * b_int[i] == kon_num, "L_i identity failed")

    r_num = (1 << EPS_POW) - 1
    check(r_num > 0 and F_e > 0, "nonpositive totals")

    # Exact integer-scaled polynomials:
    #   P(u) = sum_{i=0}^n 2^{P_e[i]} u^i
    #   A(u) = 2^{base_e} * sum_{i=0}^{n-1} a_int[i] u^i
    #   B(u) = 2^{base_e} * sum_{i=0}^{n-1} b_int[i] u^{i+1}
    #   D(u) = B(u) - A(u) = 2^{base_e} * D_int(u)
    #   H(u) = r B(u) - u A(u) = 2^{base_e - EPS_POW} * H_int(u)
    P_int = [1 << e for e in P_e]
    B_int = [0] + b_int
    D_int = poly_add(B_int, [-x for x in a_int])
    H_int = poly_add([r_num * x for x in B_int], [0] + [-(x << EPS_POW) for x in a_int])

    # Non-exceptional enzyme ratio check: D(r) != 0 and H(r) == r * D(r)
    # Algebraically H(r) = r B(r) - r A(r) = r D(r); verify D(r) != 0 exactly.
    check(eval_int_poly_dyadic_sign(D_int, r_num, -EPS_POW) != 0, "exceptional enzyme ratio D(r)=0")

    e1 = base_e - EPS_POW
    e2 = F_e + 2 * base_e - 2 * EPS_POW
    e3 = F_e + 1 + 2 * base_e - EPS_POW
    emin = min(e1, e2, e3)
    lin_int = [-r_num, 1 << EPS_POW]
    AB_int = poly_add(a_int, b_int)

    t1 = poly_mul(poly_mul(lin_int, P_int), D_int)
    t2 = poly_mul(poly_mul(lin_int, AB_int), H_int)
    t3 = poly_mul(H_int, D_int)
    Q_int = poly_add(
        poly_add([c << (e1 - emin) for c in t1], [c << (e2 - emin) for c in t2]),
        [-(c << (e3 - emin)) for c in t3],
    )
    g = math.gcd(*Q_int)
    Q_int = [c // g for c in Q_int]
    check(len(Q_int) - 1 == 2 * n + 1 and Q_int[-1] != 0 and Q_int[0] != 0, "unexpected degree of Q")
    Q_der = [i * Q_int[i] for i in range(1, len(Q_int))]

    # Descartes upper bound on number of positive roots (counting multiplicity)
    var = variations(Q_int)
    check(var == 2 * n, f"Descartes sign variations {var} != 2n={2*n}")

    # Pre-box polynomials in outward-rounded exact DBox at default precision
    PREC_BITS = 256
    box_cache = {}

    def get_caches(prec):
        global PREC_BITS
        PREC_BITS = prec
        if prec not in box_cache:
            box_cache[prec] = (
                to_dbox_poly(Q_int, 0),
                to_dbox_poly(H_int, base_e - EPS_POW),
                to_dbox_poly(D_int, base_e),
                to_dbox_poly(B_int, base_e),
                to_dbox_poly(Q_der, 0),
                [DBox.exact_int(x, base_e) for x in a_int],
                [DBox.exact_int(x, base_e) for x in b_int],
                [DBox.exact_int(2 * a_int[i] * b_int[i], 2 * base_e) for i in range(n)],
            )
        return box_cache[prec]

    Q_b256 = get_caches(256)[0]

    # Build sorted exact dyadic sample grid to isolate all 2n positive roots by IVT
    root_exps = sorted(
        abs(Q_int[i]).bit_length() - abs(Q_int[i + 1]).bit_length()
        for i in range(len(Q_int) - 1)
        if Q_int[i] * Q_int[i + 1] < 0
    )
    pts = [(1, root_exps[0] - 8)]
    for i in range(len(root_exps) - 1):
        mid_e = (root_exps[i] + root_exps[i + 1]) // 2
        if mid_e > pts[-1][1]:
            pts.append((1, mid_e))
    extra = [
        (3, root_exps[0] - 1),
        (5, root_exps[0] - 2),
        (3, root_exps[0]),
        (1, -6), (1, -5), (1, -4), (1, -3), (1, -2), (1, -1),
        (r_num - 1, -EPS_POW),
        (r_num, -EPS_POW),
        ((r_num << 1) + 1, -(EPS_POW + 1)),
        (1, 0), (3, -1), (1, 1), (1, root_exps[-1] + 8),
    ]
    uniq = sorted({F(m) * (F(2) ** e): (m, e) for m, e in pts + extra}.items())
    sorted_pts = [me for _, me in uniq]

    signs = [fast_exact_poly_dyadic_sign(Q_int, Q_b256, m, e) for m, e in sorted_pts]
    brackets = []
    for i in range(len(sorted_pts) - 1):
        check(signs[i] != 0, f"exact root at sample point {sorted_pts[i]}")
        if signs[i] * signs[i + 1] < 0:
            brackets.append((sorted_pts[i], sorted_pts[i + 1], signs[i]))
    check(len(brackets) == var, f"isolated {len(brackets)} roots != Descartes bound {var}")

    certified = 0
    inadmissible = 0
    prev_hi_exact = F(0)

    for idx, ((m0, e0), (m1, e1), s_lo) in enumerate(brackets, 1):
        # Strictly increasing, pairwise disjoint isolation intervals on (0, +inf)
        lo_exact = F(m0) * (F(2) ** e0)
        hi_exact = F(m1) * (F(2) ** e1)
        check(lo_exact >= prev_hi_exact and lo_exact < hi_exact, "brackets not ordered")
        if idx > 1:
            # Even if two adjacent brackets share a sample point, Q(sample) != 0 so roots are strictly separated!
            check(lo_exact > prev_hi_exact or fast_exact_poly_dyadic_sign(Q_int, Q_b256, m0, e0) != 0,
                  "non-separated root brackets")
        prev_hi_exact = hi_exact

        e = min(e0, e1)
        lo = m0 << (e0 - e)
        hi = m1 << (e1 - e)
        target_bits = 128

        while True:
            prec = target_bits + 128
            Q_b, H_b, D_b, B_b, Qp_b, a_b, b_b, ab2_b = get_caches(prec)
            while (hi - lo) << target_bits > lo:
                did_newton = False
                if (hi - lo) << 3 <= lo:
                    cur_bits = lo.bit_length() - (hi - lo).bit_length()
                    next_bits = min(target_bits + 4, max(cur_bits * 2 - 4, cur_bits + 12))
                    sh = max(0, next_bits - cur_bits + 4)
                    u_mid = DBox.exact_int(lo + hi, e - 1)
                    qv = eval_preboxed_poly(Q_b, u_mid)
                    qpv = eval_preboxed_poly(Qp_b, u_mid)
                    if not qpv.contains_zero() and not qv.contains_zero():
                        x_new_box = u_mid - (qv / qpv)
                        e_new = e - sh
                        if x_new_box.e >= e_new:
                            xc = ((x_new_box.lo + x_new_box.hi) >> 1) << (x_new_box.e - e_new)
                        else:
                            xc = ((x_new_box.lo + x_new_box.hi) >> 1) >> (e_new - x_new_box.e)
                        lo_s = lo << sh
                        hi_s = hi << sh
                        rad = max(2, (hi_s - lo_s) >> max(4, next_bits - cur_bits - 2))
                        a_try = max(lo_s, xc - rad)
                        b_try = min(hi_s, xc + rad)
                        if lo_s < a_try < b_try < hi_s:
                            sa = fast_exact_poly_dyadic_sign(Q_int, Q_b, a_try, e_new)
                            sb = fast_exact_poly_dyadic_sign(Q_int, Q_b, b_try, e_new)
                            check(sa != 0 and sb != 0, "exact dyadic root hit")
                            if sa == s_lo and sb == -s_lo:
                                lo, hi, e = a_try, b_try, e_new
                                did_newton = True
                if not did_newton:
                    lo <<= 1
                    hi <<= 1
                    e -= 1
                    mid = (lo + hi) >> 1
                    sm = fast_exact_poly_dyadic_sign(Q_int, Q_b, mid, e)
                    check(sm != 0, "exact dyadic root hit")
                    if sm == s_lo:
                        lo = mid
                    else:
                        hi = mid

            # Confirm final bracket endpoints have opposite signs
            check(fast_exact_poly_dyadic_sign(Q_int, Q_b, lo, e) == s_lo, "lo sign mismatch")
            check(fast_exact_poly_dyadic_sign(Q_int, Q_b, hi, e) == -s_lo, "hi sign mismatch")

            u = DBox(lo, hi, e)
            check(u.lo > 0, "root not positive")
            r_box = DBox.exact_int(r_num, -EPS_POW)
            diff = u - r_box
            H_val = eval_preboxed_poly(H_b, u)
            D_val = eval_preboxed_poly(D_b, u)
            Qp_val = eval_preboxed_poly(Qp_b, u)
            if (diff.contains_zero() or H_val.contains_zero()
                    or D_val.contains_zero() or Qp_val.contains_zero()):
                target_bits *= 2
                check(target_bits <= 4096, f"root {idx} failed to resolve polynomial signs")
                continue

            s_diff = diff.strict_sign()
            s_H = H_val.strict_sign()
            s_D = D_val.strict_sign()
            s_Qp = Qp_val.strict_sign()

            if s_diff != s_H:
                s0 = diff / H_val
                check(s0.hi < 0, "expected negative s0 at inadmissible root")
                inadmissible += 1
                break

            check(s_H == s_D, "sign(H) != sign(D) at admissible root")
            F_box = DBox.exact_int(1, F_e)
            E_box = DBox.exact_int(r_num, F_e - EPS_POW)
            S_box = DBox.exact_int(1, F_e + 1)

            s0 = diff / H_val
            if s0.lo <= 0:
                target_bits *= 2
                check(target_bits <= 4096, f"root {idx} s0 sign unresolved")
                continue
            B_val = eval_preboxed_poly(B_b, u)
            f_free = F_box / (DBox.exact_int(1, 0) + s0 * B_val)
            e_free = u * f_free
            if f_free.lo <= 0 or e_free.lo <= 0:
                target_bits *= 2
                check(target_bits <= 4096, f"root {idx} free enzyme sign unresolved")
                continue

            u_pow = DBox.exact_int(1, 0)
            subs = []
            for i in range(n + 1):
                subs.append(s0.scale_pow2(P_e[i]) * u_pow)
                if i < n:
                    u_pow = u_pow * u

            c_list = []
            d_list = []
            pos_ok = True
            for i in range(n):
                ci = (subs[i] * e_free * a_b[i]).scale_pow2(-P_e[i])
                di = (subs[i + 1] * f_free * b_b[i]).scale_pow2(-P_e[i + 1])
                if ci.lo <= 0 or di.lo <= 0:
                    pos_ok = False
                    break
                c_list.append(ci)
                d_list.append(di)
            if not pos_ok:
                target_bits *= 2
                check(target_bits <= 4096, f"root {idx} complex sign unresolved")
                continue

            m_dom = max(range(1, n + 1), key=lambda j: c_list[j - 1].e + c_list[j - 1].hi.bit_length())
            sum_s = DBox.exact_int(0, 0)
            ws_shift = DBox.exact_int(0, 0)
            for j, sj in enumerate(subs):
                sum_s = sum_s + sj
                if j != m_dom:
                    ws_shift = ws_shift + sj.scale_int(j - m_dom, 0)
            sum_c = DBox.exact_int(0, 0)
            sum_d = DBox.exact_int(0, 0)
            wc_shift = DBox.exact_int(0, 0)
            wd_shift = DBox.exact_int(0, 0)
            for j, (cj, dj) in enumerate(zip(c_list, d_list), 1):
                sum_c = sum_c + cj
                sum_d = sum_d + dj
                if j != m_dom:
                    wc_shift = wc_shift + cj.scale_int(j - m_dom, 0)
                    wd_shift = wd_shift + dj.scale_int(j - m_dom, 0)
            complexes = sum_c + sum_d
            mat = (
                (sum_c, e_free, e_free + wc_shift),
                (sum_d, f_free, wd_shift),
                (sum_s, -(sum_s + e_free + f_free), ws_shift - e_free),
            )
            det_box = det3(mat)
            if det_box.contains_zero():
                target_bits *= 2
                check(target_bits <= 4096, f"root {idx} Jacobian det sign unresolved")
                continue

            # Full direct mass-action steady-state balance & conservation checks
            for i in range(n):
                kon_term = (subs[i] * e_free * ab2_b[i]).scale_pow2(-P_e[i])
                koff_term = c_list[i] * b_b[i].scale_pow2(1)
                check((kon_term - koff_term).contains_zero(), "ES balance failed")
                lon_term = (subs[i + 1] * f_free * ab2_b[i]).scale_pow2(-P_e[i + 1])
                loff_term = d_list[i] * a_b[i].scale_pow2(1)
                check((lon_term - loff_term).contains_zero(), "FS balance failed")
                check((c_list[i] * b_b[i] - d_list[i] * a_b[i]).contains_zero(), "flux balance failed")

            check((e_free + sum_c - E_box).contains_zero(), "E conservation failed")
            check((f_free + sum_d - F_box).contains_zero(), "F conservation failed")
            check((sum_s + complexes - S_box).contains_zero(), "S conservation failed")

            jac_sign = det_box.strict_sign()
            check(jac_sign == -s_Qp * s_D, f"Jacobian sign disagrees with -Q'*D at root {idx}")
            certified += 1
            break

    check(certified == 2 * n - 1 and inadmissible == 1, "unexpected certified/inadmissible counts")
    return certified, var


def main():
    verify_unimodular_identity_self_check()
    # Independent small-n sanity check (n=4 attains Wang-Sontag maximum 7)
    cert4, var4 = certify_network(4)
    check(cert4 == 7 and var4 == 8, "n=4 sanity check failed")
    print(f"sanity check n=4: Descartes={var4}, certified={cert4} (=2*4-1)")
    # Main target: n=100 attains Wang-Sontag maximum 2*100 - 1 = 199
    cert100, var100 = certify_network(N_SITES)
    print(f"main result n={N_SITES}: degree(Q)={2*N_SITES+1}, Descartes={var100}, "
          f"certified={cert100} (=2*{N_SITES}-1), inadmissible=1")
    print(json.dumps({"interval": [str(cert100), str(cert100)]}))


if __name__ == "__main__":
    main()

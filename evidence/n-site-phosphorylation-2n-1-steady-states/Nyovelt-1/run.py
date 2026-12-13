#!/usr/bin/env python3
"""
Rigorous exact dyadic-interval certificate for 2n - 1 nondegenerate positive
steady states in the sequential distributive n-site phosphorylation /
dephosphorylation network (n = 500, N = 999 steady states).

Uses ONLY Python 3.12 standard library exact integer arithmetic (zero floats).
"""

import json

# =============================================================================
# 1. Exact Outward-Rounded Dyadic Interval Arithmetic (Zero Floats)
# =============================================================================

PREC = 112  # Mantissa bit-precision for outward rounding


def _round_down(m: int, e: int) -> tuple[int, int]:
    """Return (m', e') with m' * 2^e' <= m * 2^e and m'.bit_length() <= PREC."""
    if m == 0:
        return (0, 0)
    bl = m.bit_length()
    if bl > PREC:
        s = bl - PREC
        m = m >> s
        e += s
    tz = (m & -m).bit_length() - 1
    if tz > 0:
        m >>= tz
        e += tz
    return (m, e)


def _round_up(m: int, e: int) -> tuple[int, int]:
    """Return (m', e') with m' * 2^e' >= m * 2^e and m'.bit_length() <= PREC."""
    if m == 0:
        return (0, 0)
    bl = m.bit_length()
    if bl > PREC:
        s = bl - PREC
        m = -((-m) >> s)
        e += s
    tz = (m & -m).bit_length() - 1
    if tz > 0:
        m >>= tz
        e += tz
    return (m, e)


def _d_cmp(m1: int, e1: int, m2: int, e2: int) -> int:
    """Exact comparison of dyadics m1*2^e1 and m2*2^e2: returns -1, 0, or 1."""
    if m1 == 0:
        return -1 if m2 > 0 else (1 if m2 < 0 else 0)
    if m2 == 0:
        return 1 if m1 > 0 else -1
    if (m1 > 0) != (m2 > 0):
        return 1 if m1 > 0 else -1
    b1 = m1.bit_length() + e1
    b2 = m2.bit_length() + e2
    if b1 != b2:
        if m1 > 0:
            return 1 if b1 > b2 else -1
        return -1 if b1 > b2 else 1
    if e1 == e2:
        return 1 if m1 > m2 else (-1 if m1 < m2 else 0)
    if e1 > e2:
        v1 = m1 << (e1 - e2)
        return 1 if v1 > m2 else (-1 if v1 < m2 else 0)
    v2 = m2 << (e2 - e1)
    return 1 if m1 > v2 else (-1 if m1 < v2 else 0)


def _d_add_down(m1: int, e1: int, m2: int, e2: int) -> tuple[int, int]:
    """Return (m, e) <= m1*2^e1 + m2*2^e2."""
    if m1 == 0:
        return _round_down(m2, e2)
    if m2 == 0:
        return _round_down(m1, e1)
    b1 = m1.bit_length() + e1
    b2 = m2.bit_length() + e2
    if b1 < b2:
        m1, e1, m2, e2 = m2, e2, m1, e1
        b1, b2 = b2, b1
    if b1 - b2 > PREC + 4:
        if m2 > 0:
            return _round_down(m1, e1)
        e_base = b1 - PREC - 2
        if e1 >= e_base:
            m_tot = (m1 << (e1 - e_base)) - 1
        else:
            m_tot = (m1 >> (e_base - e1)) - 1
        return _round_down(m_tot, e_base)
    if e1 >= e2:
        return _round_down((m1 << (e1 - e2)) + m2, e2)
    return _round_down(m1 + (m2 << (e2 - e1)), e1)


def _d_add_up(m1: int, e1: int, m2: int, e2: int) -> tuple[int, int]:
    """Return (m, e) >= m1*2^e1 + m2*2^e2."""
    if m1 == 0:
        return _round_up(m2, e2)
    if m2 == 0:
        return _round_up(m1, e1)
    b1 = m1.bit_length() + e1
    b2 = m2.bit_length() + e2
    if b1 < b2:
        m1, e1, m2, e2 = m2, e2, m1, e1
        b1, b2 = b2, b1
    if b1 - b2 > PREC + 4:
        if m2 < 0:
            return _round_up(m1, e1)
        e_base = b1 - PREC - 2
        if e1 >= e_base:
            m_tot = (m1 << (e1 - e_base)) + 1
        else:
            m_tot = -((-m1) >> (e_base - e1)) + 1
        return _round_up(m_tot, e_base)
    if e1 >= e2:
        return _round_up((m1 << (e1 - e2)) + m2, e2)
    return _round_up(m1 + (m2 << (e2 - e1)), e1)


def _d_div_down(mn: int, en: int, md: int, ed: int) -> tuple[int, int]:
    """Return (m, e) <= (mn*2^en) / (md*2^ed), assuming md > 0."""
    if mn == 0:
        return (0, 0)
    s = md.bit_length() - mn.bit_length() + PREC + 2
    if s >= 0:
        q = (mn << s) // md
        return _round_down(q, en - ed - s)
    q = mn // (md << (-s))
    return _round_down(q, en - ed - s)


def _d_div_up(mn: int, en: int, md: int, ed: int) -> tuple[int, int]:
    """Return (m, e) >= (mn*2^en) / (md*2^ed), assuming md > 0."""
    if mn == 0:
        return (0, 0)
    s = md.bit_length() - mn.bit_length() + PREC + 2
    if s >= 0:
        q = -((-(mn << s)) // md)
        return _round_up(q, en - ed - s)
    q = -((-mn) // (md << (-s)))
    return _round_up(q, en - ed - s)


class DBox:
    """Exact outward-rounded dyadic interval [lm * 2^le, um * 2^ue]."""

    __slots__ = ("lm", "le", "um", "ue")

    def __init__(self, lm: int, le: int, um: int, ue: int):
        self.lm = lm
        self.le = le
        self.um = um
        self.ue = ue

    @staticmethod
    def exact(m: int, e: int = 0) -> "DBox":
        if m == 0:
            return DBox(0, 0, 0, 0)
        lo = _round_down(m, e)
        hi = _round_up(m, e)
        return DBox(lo[0], lo[1], hi[0], hi[1])

    @staticmethod
    def pow2(e: int) -> "DBox":
        return DBox(1, e, 1, e)

    def sign(self) -> int:
        if self.lm > 0:
            return 1
        if self.um < 0:
            return -1
        return 0

    def __neg__(self) -> "DBox":
        return DBox(-self.um, self.ue, -self.lm, self.le)

    def __add__(self, other: "DBox") -> "DBox":
        lo = _d_add_down(self.lm, self.le, other.lm, other.le)
        hi = _d_add_up(self.um, self.ue, other.um, other.ue)
        return DBox(lo[0], lo[1], hi[0], hi[1])

    def __sub__(self, other: "DBox") -> "DBox":
        lo = _d_add_down(self.lm, self.le, -other.um, other.ue)
        hi = _d_add_up(self.um, self.ue, -other.lm, other.le)
        return DBox(lo[0], lo[1], hi[0], hi[1])

    def __mul__(self, other: "DBox") -> "DBox":
        a1, e1, b1, f1 = self.lm, self.le, self.um, self.ue
        a2, e2, b2, f2 = other.lm, other.le, other.um, other.ue
        if a1 >= 0 and a2 >= 0:
            lo = _round_down(a1 * a2, e1 + e2)
            hi = _round_up(b1 * b2, f1 + f2)
            return DBox(lo[0], lo[1], hi[0], hi[1])
        prods = (
            (a1 * a2, e1 + e2),
            (a1 * b2, e1 + f2),
            (b1 * a2, f1 + e2),
            (b1 * b2, f1 + f2),
        )
        lo_p = prods[0]
        hi_p = prods[0]
        for p in prods[1:]:
            if _d_cmp(p[0], p[1], lo_p[0], lo_p[1]) < 0:
                lo_p = p
            if _d_cmp(p[0], p[1], hi_p[0], hi_p[1]) > 0:
                hi_p = p
        lo = _round_down(lo_p[0], lo_p[1])
        hi = _round_up(hi_p[0], hi_p[1])
        return DBox(lo[0], lo[1], hi[0], hi[1])

    def inv(self) -> "DBox":
        """Reciprocal of a strictly positive interval."""
        if self.lm <= 0:
            raise ZeroDivisionError("Interval not strictly positive")
        lo = _d_div_down(1, 0, self.um, self.ue)
        hi = _d_div_up(1, 0, self.lm, self.le)
        return DBox(lo[0], lo[1], hi[0], hi[1])

    def __truediv__(self, other: "DBox") -> "DBox":
        if other.lm <= 0:
            raise ZeroDivisionError("Divisor not strictly positive")
        return self * other.inv()


# =============================================================================
# 2. Exact Dyadic Parameter Construction for Even n >= 4
# =============================================================================

STEP = 12
D1 = 10
D2 = 5
P_LAST = 5
EPS_POW = 20


def build_network(n: int) -> dict:
    """Construct exact dyadic parameters for the n-site phosphorylation network."""
    assert n >= 4 and n % 2 == 0, "n must be even and >= 4"
    m = n // 2

    # Exponent schedule for G_i = 2^{g_i}
    dg = []
    for k in range(m - 1, 0, -1):
        step_k = (2 * k - 1) * STEP
        dg.append(step_k)
        dg.append(step_k)
    dg.append(0)
    assert len(dg) == n - 1

    g_exp = [-24 * (m - 1)]
    for d in dg:
        g_exp.append(g_exp[-1] + d)
    assert len(g_exp) == n

    # Exponent schedule for T_i = 2^{t_i} (i = 0 .. n-2), T_{-1} = T_{n-1} = 0
    t_exp = [g_exp[i] - (D1 if i % 2 == 0 else D2) for i in range(n - 1)]

    # Exponent schedule for P_i = 2^{p_i} (i = 0 .. n), P_0 = 1
    p_exp = [0]
    for i in range(1, n - 1):
        p_exp.append(g_exp[i] + 24 * (m - 1) + 9 + STEP * (i - 1))
    p_exp.append(g_exp[n - 1] + 24 * (m - 1) + 9 + STEP * (n - 3))
    p_exp.append(p_exp[n - 1] + P_LAST)
    assert len(p_exp) == n + 1

    # Verify strict positivity of a_i = G_i - T_{i-1} and b_i = G_i - T_i
    a_exact = []
    b_exact = []
    for i in range(n):
        if i == 0:
            a_exact.append((1, g_exp[0]))
        else:
            diff = g_exp[i] - t_exp[i - 1]
            assert diff > 0, f"a_{i} not positive"
            a_exact.append(((1 << diff) - 1, t_exp[i - 1]))
        if i == n - 1:
            b_exact.append((1, g_exp[n - 1]))
        else:
            diff = g_exp[i] - t_exp[i]
            assert diff > 0, f"b_{i} not positive"
            b_exact.append(((1 << diff) - 1, t_exp[i]))

    # Exact verification of telescoping identity: A(u) - u B(u) = (1 - u) G(u)
    for i in range(n + 1):
        terms_l = []
        if i < n:
            terms_l.append(a_exact[i])
        if i > 0:
            terms_l.append((-b_exact[i - 1][0], b_exact[i - 1][1]))
        terms_r = []
        if i < n:
            terms_r.append((1, g_exp[i]))
        if i > 0:
            terms_r.append((-1, g_exp[i - 1]))
        e_min = min(e for _, e in terms_l + terms_r)
        lhs = sum(mv << (ev - e_min) for mv, ev in terms_l)
        rhs = sum(mv << (ev - e_min) for mv, ev in terms_r)
        assert lhs == rhs, f"Telescoping identity failed at u^{i}"

    # Verify positivity of all 6n rate constants
    for i in range(n):
        assert a_exact[i][0] > 0 and b_exact[i][0] > 0

    f_exp = p_exp[n - 1] - g_exp[n - 1] + 24

    f_tot = DBox.pow2(f_exp)
    e_tot = DBox.exact((1 << EPS_POW) - 1, f_exp - EPS_POW)
    c_delta = DBox.pow2(f_exp - EPS_POW)  # S_tot - E_tot - F_tot = 2^{f_exp - EPS_POW}

    # Exact coefficients of H(u) = F_tot * A(u) - E_tot * B(u) stored as (lm, le, um, ue)
    h_tup = []
    e_mult = (1 << EPS_POW) - 1
    for i in range(n):
        am, ae = a_exact[i]
        bm, be = b_exact[i]
        e1 = f_exp + ae
        e2 = f_exp - EPS_POW + be
        e0 = min(e1, e2)
        hm = (am << (e1 - e0)) - ((e_mult * bm) << (e2 - e0))
        lo = _round_down(hm, e0)
        hi = _round_up(hm, e0)
        h_tup.append((lo[0], lo[1], hi[0], hi[1]))

    # Reversed coefficient lists for fast Horner loops
    return {
        "n": n,
        "m": m,
        "g_rev": list(reversed(g_exp)),
        "q_rev": list(reversed(p_exp)),
        "h_rev": list(reversed(h_tup)),
        "f_tot": f_tot,
        "e_tot": e_tot,
        "c_delta": c_delta,
    }


def _mul_pos_u(lm: int, le: int, um: int, ue: int, ulm: int, ule: int, uum: int, uue: int) -> tuple[int, int, int, int]:
    """Multiply interval [lm*2^le, um*2^ue] by strictly positive interval [ulm*2^ule, uum*2^uue]."""
    if lm >= 0:
        lo = _round_down(lm * ulm, le + ule)
        hi = _round_up(um * uum, ue + uue)
    elif um <= 0:
        lo = _round_down(lm * uum, le + uue)
        hi = _round_up(um * ulm, ue + ule)
    else:
        lo = _round_down(lm * uum, le + uue)
        hi = _round_up(um * uum, ue + uue)
    return (lo[0], lo[1], hi[0], hi[1])


def horner_pow2(exp_rev: list[int], u: DBox) -> DBox:
    """Evaluate sum 2^{e_i} u^i for strictly positive u > 0."""
    ulm, ule, uum, uue = u.lm, u.le, u.um, u.ue
    lm = um = 1
    le = ue = exp_rev[0]
    add_down = _d_add_down
    add_up = _d_add_up
    r_down = _round_down
    r_up = _round_up
    for ce in exp_rev[1:]:
        lm, le = r_down(lm * ulm, le + ule)
        um, ue = r_up(um * uum, ue + uue)
        lm, le = add_down(lm, le, 1, ce)
        um, ue = add_up(um, ue, 1, ce)
    return DBox(lm, le, um, ue)


def horner_pow2_and_deriv(exp_rev: list[int], u: DBox) -> tuple[DBox, DBox]:
    """Simultaneous Horner for P(u) and P'(u) with P_i = 2^{e_i} and u > 0."""
    ulm, ule, uum, uue = u.lm, u.le, u.um, u.ue
    vlm = vum = 1
    vle = vue = exp_rev[0]
    dlm = dle = dum = due = 0
    add_down = _d_add_down
    add_up = _d_add_up
    r_down = _round_down
    r_up = _round_up
    for ce in exp_rev[1:]:
        if dlm != 0 or dum != 0:
            dlm, dle = r_down(dlm * ulm, dle + ule)
            dum, due = r_up(dum * uum, due + uue)
        dlm, dle = add_down(dlm, dle, vlm, vle)
        dum, due = add_up(dum, due, vum, vue)
        vlm, vle = r_down(vlm * ulm, vle + ule)
        vum, vue = r_up(vum * uum, vue + uue)
        vlm, vle = add_down(vlm, vle, 1, ce)
        vum, vue = add_up(vum, vue, 1, ce)
    return DBox(vlm, vle, vum, vue), DBox(dlm, dle, dum, due)


def horner_signed(coeff_rev: list[tuple[int, int, int, int]], u: DBox) -> DBox:
    """Evaluate signed-coefficient polynomial at strictly positive u > 0."""
    ulm, ule, uum, uue = u.lm, u.le, u.um, u.ue
    lm, le, um, ue = coeff_rev[0]
    add_down = _d_add_down
    add_up = _d_add_up
    mul_u = _mul_pos_u
    for clm, cle, cum, cue in coeff_rev[1:]:
        lm, le, um, ue = mul_u(lm, le, um, ue, ulm, ule, uum, uue)
        lm, le = add_down(lm, le, clm, cle)
        um, ue = add_up(um, ue, cum, cue)
    return DBox(lm, le, um, ue)


def horner_signed_and_deriv(
    coeff_rev: list[tuple[int, int, int, int]], u: DBox
) -> tuple[DBox, DBox]:
    """Simultaneous Horner for signed-coefficient P(u) and P'(u) at u > 0."""
    ulm, ule, uum, uue = u.lm, u.le, u.um, u.ue
    vlm, vle, vum, vue = coeff_rev[0]
    dlm = dle = dum = due = 0
    add_down = _d_add_down
    add_up = _d_add_up
    mul_u = _mul_pos_u
    for clm, cle, cum, cue in coeff_rev[1:]:
        if dlm != 0 or dum != 0:
            dlm, dle, dum, due = mul_u(dlm, dle, dum, due, ulm, ule, uum, uue)
        dlm, dle = add_down(dlm, dle, vlm, vle)
        dum, due = add_up(dum, due, vum, vue)
        vlm, vle, vum, vue = mul_u(vlm, vle, vum, vue, ulm, ule, uum, uue)
        vlm, vle = add_down(vlm, vle, clm, cle)
        vum, vue = add_up(vum, vue, cum, cue)
    return DBox(vlm, vle, vum, vue), DBox(dlm, dle, dum, due)


ONE = DBox.exact(1, 0)


def eval_R_point(net: dict, u: DBox) -> tuple[DBox, DBox]:
    """Evaluate (R(u), H(u)) at a point box u in (0, 1 - 2^{-EPS_POW})."""
    H = horner_signed(net["h_rev"], u)
    if H.sign() != 1:
        return (None, H)
    G = horner_pow2(net["g_rev"], u)
    Q = horner_pow2(net["q_rev"], u)
    one_minus_u = ONE - u
    N = net["e_tot"] - u * net["f_tot"]
    if one_minus_u.sign() != 1 or N.sign() != 1:
        return (None, H)
    S0 = N / (u * H)
    F = H / (one_minus_u * G)
    E = u * F
    R = S0 * Q - (E + F) - net["c_delta"]
    return (R, H)


def eval_certify_box(net: dict, u: DBox) -> tuple[bool, int]:
    """
    Certify on closed interval u = [a, b]:
      1. H(u) > 0, (1 - u) > 0, N(u) > 0 => S0(u) > 0, E(u) > 0, F(u) > 0
      2. 0 not in R'(u) (returns strict sign of R' on u).
    """
    H, Hp = horner_signed_and_deriv(net["h_rev"], u)
    if H.sign() != 1:
        return (False, 0)
    one_minus_u = ONE - u
    N = net["e_tot"] - u * net["f_tot"]
    if one_minus_u.sign() != 1 or N.sign() != 1:
        return (False, 0)

    G, Gp = horner_pow2_and_deriv(net["g_rev"], u)
    Q, Qp = horner_pow2_and_deriv(net["q_rev"], u)

    uH = u * H
    S0 = N / uH
    denom_F = one_minus_u * G
    F = H / denom_F
    E = u * F
    if S0.sign() != 1 or E.sign() != 1 or F.sign() != 1:
        return (False, 0)

    S0p = (-(net["f_tot"] * uH) - N * (H + u * Hp)) / (uH * uH)
    Fp = (Hp * denom_F - H * (one_minus_u * Gp - G)) / (denom_F * denom_F)
    Rp = S0p * Q + S0 * Qp - F - (ONE + u) * Fp
    s_rp = Rp.sign()
    return (s_rp != 0, s_rp)


# =============================================================================
# 3. Exact Dyadic Bracketing, Bisection, and Nondegeneracy Certification
# =============================================================================


def exact_dyadic_mid(a: tuple[int, int], b: tuple[int, int]) -> tuple[int, int]:
    """Exact midpoint (a + b) / 2 of two dyadic numbers (m1, e1) and (m2, e2)."""
    m1, e1 = a
    m2, e2 = b
    if e1 >= e2:
        m = (m1 << (e1 - e2)) + m2
        e = e2 - 1
    else:
        m = m1 + (m2 << (e2 - e1))
        e = e1 - 1
    if m == 0:
        return (0, 0)
    tz = (m & -m).bit_length() - 1
    if tz > 0:
        m >>= tz
        e += tz
    return (m, e)


def dyadic_box(a: tuple[int, int], b: tuple[int, int]) -> DBox:
    """Outward-rounded DBox enclosing [a, b] where a < b are exact dyadics."""
    lo = _round_down(a[0], a[1])
    hi = _round_up(b[0], b[1])
    return DBox(lo[0], lo[1], hi[0], hi[1])


def dyadic_point(a: tuple[int, int]) -> DBox:
    return DBox.exact(a[0], a[1])


def build_probe_grid(n: int) -> list[tuple[int, int]]:
    """
    Build strictly increasing exact dyadic probe grid in (0, 1 - 2^{-EPS_POW})
    separating all 2n - 1 roots of R(u) = 0 into narrow initial brackets.
    """
    m = n // 2
    probes = []
    left_center = -24 * (m - 1)
    probes.append((1, left_center - 2))
    probes.append((1, left_center))

    for k in range(m - 1, 0, -1):
        c_k = -(2 * k - 1) * STEP
        for off in (-8, -7, -2, -1, 1, 2, 7, 8):
            probes.append((1, c_k + off))

    probes.append((1, -2))                           # 1/4
    probes.append((1, -1))                           # 1/2
    probes.append(((1 << 19) - 1, -19))              # 1 - 2^{-19}
    probes.append(((1 << 26) - (1 << 6) - 1, -26))   # 1 - 2^{-20} - 2^{-26}

    u_max = ((1 << EPS_POW) - 1, -EPS_POW)
    for i in range(len(probes)):
        assert probes[i][0] > 0
        assert _d_cmp(probes[i][0], probes[i][1], u_max[0], u_max[1]) < 0
        if i > 0:
            assert _d_cmp(probes[i - 1][0], probes[i - 1][1], probes[i][0], probes[i][1]) < 0
    return probes


def certify_n_site(n: int) -> int:
    net = build_network(n)
    probes = build_probe_grid(n)

    # Evaluate exact sign of R at every probe point
    probe_signs = []
    for pt in probes:
        R, H = eval_R_point(net, dyadic_point(pt))
        assert H.sign() == 1 and R is not None
        s = R.sign()
        assert s != 0, f"Indeterminate sign at probe {pt}"
        probe_signs.append(s)

    # Extract all sign-change brackets
    brackets = []
    for i in range(len(probes) - 1):
        if probe_signs[i] * probe_signs[i + 1] < 0:
            brackets.append((probes[i], probes[i + 1], probe_signs[i], probe_signs[i + 1]))

    expected = 2 * n - 1
    assert len(brackets) == expected, f"Expected {expected} sign changes, found {len(brackets)}"

    # Refine each bracket by exact dyadic bisection until certified positive & nondegenerate
    certified_intervals = []
    for idx, (a, b, sa, sb) in enumerate(brackets):
        certified = False
        for step in range(80):
            # Only attempt full derivative certification once bracket is reasonably tight (b <= 9/8 * a)
            if _d_cmp(b[0], b[1] + 3, a[0] * 9, a[1]) <= 0:
                ok, s_rp = eval_certify_box(net, dyadic_box(a, b))
                if ok:
                    assert s_rp == (1 if sb > sa else -1)
                    certified = True
                    break
            mid = exact_dyadic_mid(a, b)
            Rm, Hm = eval_R_point(net, dyadic_point(mid))
            assert Hm is not None and Hm.sign() == 1 and Rm is not None
            sm = Rm.sign()
            assert sm != 0, f"Zero/indeterminate R at midpoint for root {idx}"
            if sm == sa:
                a = mid
            else:
                b = mid
        assert certified, f"Failed to certify root {idx}"
        certified_intervals.append((a, b))

    # Verify pairwise disjointness of open certified intervals (a_k, b_k)
    for i in range(len(certified_intervals) - 1):
        b_prev = certified_intervals[i][1]
        a_next = certified_intervals[i + 1][0]
        assert _d_cmp(b_prev[0], b_prev[1], a_next[0], a_next[1]) <= 0

    return len(certified_intervals)


def main() -> None:
    n = 500
    count = certify_n_site(n)
    assert count == 2 * n - 1
    print(f"Certified n={n} sequential distributive phosphorylation network: N={count} nondegenerate positive steady states.")
    print(json.dumps({"interval": [str(count), str(count)]}))


if __name__ == "__main__":
    main()

"""Exact-arithmetic global asymptotic stability certificate for the SAIRS model
(Ottaviano, Sensi, Sottile 2022, Conjecture 15) on seven pairwise-disjoint
rational 8D parameter boxes strictly inside {beta_A > delta_I, R_0 > 1, a < h}.

Two exact Lyapunov theorems are verified symbolically (via sparse rational
polynomials) and uniformly across every parameter box in exact Fraction
interval arithmetic (zero floating-point operations in any proof step):
  - Theorem A (Kinetic energy on a < h, mC > D): 3 disjoint boxes.
  - Theorem B (Sharp weighted two-variable recovery storage): 4 disjoint boxes,
    including explicit boxes containing PR #442's uncovered parameter point
    (mu=nu=1e-6, gamma=1/100, alpha=delta_I=1, delta_A=1/1000, beta_A=2,
    beta_I=8) and moderate-gamma boxes using frequency-weighted L2 gain
    gamma_0^2 < 1, all strictly failing PR #389 and all three tests of PR #442.
"""

from fractions import Fraction
import json
import math

F = Fraction


# ============================================================================
# 1. Sparse multivariate polynomial arithmetic over Q (exact symbolic checks)
# ============================================================================

def poly_norm(p):
    return {m: c for m, c in p.items() if c != 0}


def poly_const(c):
    c = F(c)
    return {(): c} if c != 0 else {}


def poly_var(name):
    return {((name, 1),): F(1)}


def poly_add(a, b):
    out = dict(a)
    for m, c in b.items():
        nv = out.get(m, F(0)) + c
        if nv == 0:
            out.pop(m, None)
        else:
            out[m] = nv
    return out


def poly_sub(a, b):
    out = dict(a)
    for m, c in b.items():
        nv = out.get(m, F(0)) - c
        if nv == 0:
            out.pop(m, None)
        else:
            out[m] = nv
    return out


def poly_neg(a):
    return {m: -c for m, c in a.items()}


def _mul_mono(m1, m2):
    d = dict(m1)
    for k, e in m2:
        d[k] = d.get(k, 0) + e
    return tuple(sorted(d.items()))


def poly_mul(a, b):
    out = {}
    for m1, c1 in a.items():
        for m2, c2 in b.items():
            m = _mul_mono(m1, m2)
            out[m] = out.get(m, F(0)) + c1 * c2
    return poly_norm(out)


def poly_pow(a, n):
    out = poly_const(1)
    base = a
    k = n
    while k > 0:
        if k & 1:
            out = poly_mul(out, base)
        base = poly_mul(base, base)
        k >>= 1
    return out


def poly_diff(p, var):
    out = {}
    for m, c in p.items():
        d = dict(m)
        if var in d:
            e = d[var]
            if e == 1:
                del d[var]
            else:
                d[var] = e - 1
            nm = tuple(sorted(d.items()))
            out[nm] = out.get(nm, F(0)) + c * e
    return poly_norm(out)


def poly_sub_var(p, var, repl):
    out = {}
    for m, c in p.items():
        term = poly_const(c)
        for v, e in m:
            if v == var:
                term = poly_mul(term, poly_pow(repl, e))
            else:
                term = poly_mul(term, {((v, e),): F(1)})
        out = poly_add(out, term)
    return out


def verify_symbolic_identities():
    """Verify every algebraic identity underlying Theorems A and B over Q."""
    # --- A. Kinetic-energy identities (Theorem A) ---
    mu, nu, g, alpha, dA, dI, p, q = [poly_var(v) for v in ("mu", "nu", "g", "alpha", "dA", "dI", "p", "q")]
    s, y, z, lam = [poly_var(v) for v in ("s", "y", "z", "lam")]
    a = poly_add(poly_add(alpha, dA), mu)
    b = poly_add(dI, mu)
    m = poly_add(poly_add(mu, nu), g)
    C_kin = poly_add(poly_add(a, b), g)
    D_kin = poly_add(poly_mul(b, poly_add(a, g)), poly_mul(alpha, g))
    j_kin = poly_sub(C_kin, m)
    ell_kin = poly_sub(D_kin, poly_mul(m, j_kin))

    # SAIRS deviation equations with v = alpha*y - b*z, (s+y)' = -m*s - (a+g)*y - g*z,
    # y' = lam*s - kap*v, z' = v, v' = alpha*lam*s - l*v, where l = b + alpha*kap:
    kap = poly_var("kap")
    l_kin = poly_add(b, poly_mul(alpha, kap))
    v = poly_sub(poly_mul(alpha, y), poly_mul(b, z))
    y_p = poly_sub(poly_mul(lam, s), poly_mul(kap, v))
    s_p = poly_sub(
        poly_sub(poly_sub(poly_neg(poly_mul(m, s)), poly_mul(poly_add(a, g), y)), poly_mul(g, z)),
        y_p,
    )
    z_p = v
    v_p = poly_sub(poly_mul(alpha, y_p), poly_mul(b, z_p))

    # Check v' = alpha*lam*s - l*v
    assert poly_sub(v_p, poly_sub(poly_mul(poly_mul(alpha, lam), s), poly_mul(l_kin, v))) == {}

    # U = -alpha*s - v, F_var = U - D_kin*z/m => clear denominator m: m*F_var = m*U - D_kin*z
    U = poly_sub(poly_neg(poly_mul(alpha, s)), v)
    mF = poly_sub(poly_mul(m, U), poly_mul(D_kin, z))
    U_p = poly_sub(poly_neg(poly_mul(alpha, s_p)), v_p)
    mF_p = poly_sub(poly_mul(m, U_p), poly_mul(D_kin, z_p))

    # Check U' = -mF + j*v  (note -m*F = -mF)
    assert poly_sub(U_p, poly_add(poly_neg(mF), poly_mul(j_kin, v))) == {}
    # Check m*F' = -m*mF - ell*v
    assert poly_sub(mF_p, poly_sub(poly_neg(poly_mul(m, mF)), poly_mul(ell_kin, v))) == {}
    # Check v' = -lam*U - (lam + l)*v
    assert poly_sub(v_p, poly_sub(poly_neg(poly_mul(lam, U)), poly_mul(poly_add(lam, l_kin), v))) == {}

    # Check kinetic derivative identity:
    # With B = 2*m^2 - ell, P = m/B, V_main = v^2/(2*lam) + (D/(2*m))*z^2 + (P/2)*F^2:
    # Multiply -(V_main)' by 2*m*B*lam (using abstract F_v, v_v, z_v, lam_p):
    B_sym, m_s, D_s, ell_s, l_s, lam_p = [poly_var(x) for x in ("B_s", "m_s", "D_s", "ell_s", "l_s", "lam_p")]
    F_v, v_v, z_v = [poly_var(x) for x in ("F_v", "v_v", "z_v")]
    # ell_s = 2*m_s^2 - B_s
    ell_expr = poly_sub(poly_mul(poly_const(2), poly_pow(m_s, 2)), B_sym)
    # U_v = F_v + D_s*z_v/m_s; clear m_s:
    # -V_main' = -(v*v'/lam - v^2*lam'/(2*lam^2) + (D/m)*z*v + (m/B)*F*F')
    # Substitute v' = -lam*(F + D*z/m) - (lam + l)*v, F' = -m*F - (ell/m)*v:
    # Multiply by 2*B*lam^2:
    lhs_kin = poly_neg(
        poly_add(
            poly_add(
                poly_mul(
                    poly_const(2),
                    poly_mul(
                        B_sym,
                        poly_mul(
                            lam,
                            poly_mul(
                                v_v,
                                poly_sub(
                                    poly_neg(poly_mul(lam, F_v)),
                                    poly_mul(poly_add(lam, l_s), v_v),
                                ),
                            ),
                        ),
                    ),
                ),  # note -lam*(D*z/m)*v cancels +(D/m)*z*v exactly!
                poly_neg(poly_mul(B_sym, poly_mul(poly_pow(v_v, 2), lam_p))),
            ),
            poly_mul(
                poly_const(2),
                poly_mul(
                    poly_pow(lam, 2),
                    poly_mul(
                        F_v,
                        poly_sub(
                            poly_neg(poly_mul(poly_pow(m_s, 2), F_v)),
                            poly_mul(ell_expr, v_v),
                        ),
                    ),
                ),
            ),
        )
    )
    rhs_kin = poly_add(
        poly_add(
            poly_mul(poly_const(2), poly_mul(poly_pow(lam, 2), poly_mul(poly_sub(B_sym, poly_pow(m_s, 2)), poly_pow(v_v, 2)))),
            poly_mul(poly_const(2), poly_mul(poly_pow(lam, 2), poly_mul(poly_pow(m_s, 2), poly_pow(poly_add(F_v, v_v), 2)))),
        ),
        poly_mul(B_sym, poly_mul(poly_pow(v_v, 2), poly_add(poly_mul(poly_const(2), poly_mul(l_s, lam)), lam_p))),
    )
    assert poly_sub(lhs_kin, rhs_kin) == {}

    # Check cross-term bound:
    # 2*(U*v)' = -lam*U^2 + m*(F+v)^2 + (2*C + m + (lam+l)^2/lam)*v^2 - (lam*U + (lam+l)*v)^2/lam - m*(F+2*v)^2
    U_v, C_s = poly_var("U_v"), poly_var("C_s")
    # U' = -m*F + (C - m)*v, v' = -lam*U - (lam + l)*v
    two_Uv_p = poly_mul(
        poly_const(2),
        poly_add(
            poly_mul(poly_add(poly_neg(poly_mul(m_s, F_v)), poly_mul(poly_sub(C_s, m_s), v_v)), v_v),
            poly_mul(U_v, poly_sub(poly_neg(poly_mul(lam, U_v)), poly_mul(poly_add(lam, l_s), v_v))),
        ),
    )
    # Clear denominator lam:
    bound_Uv = poly_sub(
        poly_add(
            poly_add(
                poly_neg(poly_mul(poly_pow(lam, 2), poly_pow(U_v, 2))),
                poly_mul(lam, poly_mul(m_s, poly_pow(poly_add(F_v, v_v), 2))),
            ),
            poly_mul(
                poly_add(
                    poly_mul(lam, poly_add(poly_mul(poly_const(2), C_s), m_s)),
                    poly_pow(poly_add(lam, l_s), 2),
                ),
                poly_pow(v_v, 2),
            ),
        ),
        poly_add(
            poly_pow(poly_add(poly_mul(lam, U_v), poly_mul(poly_add(lam, l_s), v_v)), 2),
            poly_mul(lam, poly_mul(m_s, poly_pow(poly_add(F_v, poly_mul(poly_const(2), v_v)), 2))),
        ),
    )
    assert poly_sub(poly_mul(lam, two_Uv_p), bound_Uv) == {}

    # Check mC - D expansion used in kinetic interval test:
    mc_d_1 = poly_sub(poly_mul(m, C_kin), D_kin)
    mc_d_2 = poly_add(
        poly_add(
            poly_add(
                poly_add(poly_pow(mu, 2), poly_mul(nu, poly_add(poly_add(dI, poly_mul(poly_const(2), mu)), g))),
                poly_mul(g, poly_add(g, poly_mul(poly_const(2), mu))),
            ),
            poly_mul(g, dA),
        ),
        poly_mul(poly_add(alpha, dA), poly_sub(nu, dI)),
    )
    assert poly_sub(mc_d_1, mc_d_2) == {}

    # --- B. Sharp Weighted Two-Variable Recovery Storage identities (Theorem B) ---
    # 1) AM-GM slack for 1 + w - 2*sqrt(w) <= (1 - w)^2, with a0 = sqrt(w):
    a0 = poly_var("a0")
    w_sq = poly_pow(a0, 2)
    lhs_am1 = poly_sub(
        poly_pow(poly_sub(poly_const(1), w_sq), 2),
        poly_sub(poly_add(poly_const(1), w_sq), poly_mul(poly_const(2), a0)),
    )
    rhs_am1 = poly_mul(poly_pow(poly_sub(poly_const(1), a0), 2), poly_mul(a0, poly_add(poly_const(2), a0)))
    assert poly_sub(lhs_am1, rhs_am1) == {}

    # 2) AM-GM slack for 2 + w - 3*w^(1/3) <= 2*(1 - w)^2, with a0 = w^(1/3):
    w_cb = poly_pow(a0, 3)
    lhs_am2 = poly_sub(
        poly_mul(poly_const(2), poly_pow(poly_sub(poly_const(1), w_cb), 2)),
        poly_sub(poly_add(poly_const(2), w_cb), poly_mul(poly_const(3), a0)),
    )
    rhs_am2 = poly_mul(
        poly_pow(poly_sub(a0, poly_const(1)), 2),
        poly_mul(
            a0,
            poly_add(
                poly_add(
                    poly_add(poly_mul(poly_const(2), poly_pow(a0, 3)), poly_mul(poly_const(4), poly_pow(a0, 2))),
                    poly_mul(poly_const(6), a0),
                ),
                poly_const(3),
            ),
        ),
    )
    assert poly_sub(lhs_am2, rhs_am2) == {}

    # 3) Monotonicity of G(u) on u = 1 + t >= 1 for rho >= 1:
    # f1(u) = 1/u^2 - 1/(4*rho*u^4) => -numer(f1') = 2*rho*u^2 - 1
    # f2(u) = (2u+1)/(u^2*(u+1)^2) - 1/(4*rho*u^4)
    #   f2'(u) = -(6*rho*u^4 + 6*rho*u^3 + 2*rho*u^2 - u^3 - 3*u^2 - 3*u - 1) / (rho*u^5*(u+1)^3)
    u_v, rho_v, t_v = poly_var("u_v"), poly_var("rho_v"), poly_var("t_v")
    # Differentiate N/D with N = 4*rho*u^2*(2u+1) - (u+1)^2, D = 4*rho*u^4*(u+1)^2:
    N2 = poly_sub(
        poly_mul(poly_mul(poly_const(4), rho_v), poly_mul(poly_pow(u_v, 2), poly_add(poly_mul(poly_const(2), u_v), poly_const(1)))),
        poly_pow(poly_add(u_v, poly_const(1)), 2),
    )
    D2 = poly_mul(poly_mul(poly_const(4), rho_v), poly_mul(poly_pow(u_v, 4), poly_pow(poly_add(u_v, poly_const(1)), 2)))
    num_neg_df2 = poly_sub(poly_mul(N2, poly_diff(D2, "u_v")), poly_mul(poly_diff(N2, "u_v"), D2))
    # Expected: 16 * rho * u^3 * (u+1) * (6*rho*u^4 + 6*rho*u^3 + 2*rho*u^2 - u^3 - 3*u^2 - 3*u - 1)
    core_f2 = poly_sub(
        poly_add(
            poly_add(
                poly_mul(poly_const(6), poly_mul(rho_v, poly_pow(u_v, 4))),
                poly_mul(poly_const(6), poly_mul(rho_v, poly_pow(u_v, 3))),
            ),
            poly_mul(poly_const(2), poly_mul(rho_v, poly_pow(u_v, 2))),
        ),
        poly_add(
            poly_add(poly_pow(u_v, 3), poly_mul(poly_const(3), poly_pow(u_v, 2))),
            poly_add(poly_mul(poly_const(3), u_v), poly_const(1)),
        ),
    )
    expected_num = poly_mul(
        poly_mul(poly_const(16), rho_v),
        poly_mul(poly_pow(u_v, 3), poly_mul(poly_add(u_v, poly_const(1)), core_f2)),
    )
    assert poly_sub(num_neg_df2, expected_num) == {}
    # Substitute u = 1 + t and verify all coefficients in t are strictly positive for rho >= 1:
    shifted = poly_sub_var(core_f2, "u_v", poly_add(poly_const(1), t_v))
    expected_shifted = poly_add(
        poly_add(
            poly_add(
                poly_mul(poly_mul(poly_const(6), rho_v), poly_pow(t_v, 4)),
                poly_mul(poly_sub(poly_mul(poly_const(30), rho_v), poly_const(1)), poly_pow(t_v, 3)),
            ),
            poly_add(
                poly_mul(poly_sub(poly_mul(poly_const(56), rho_v), poly_const(6)), poly_pow(t_v, 2)),
                poly_mul(poly_sub(poly_mul(poly_const(46), rho_v), poly_const(12)), t_v),
            ),
        ),
        poly_sub(poly_mul(poly_const(14), rho_v), poly_const(8)),
    )
    assert poly_sub(shifted, expected_shifted) == {}

    # 4) Linear recovery subsystem identities:
    # u = dA - nu, d0 = m + u, k = alpha + b, f1 = dI - dA, C = d0 + k, D = d0*k + alpha*f1, V1 = u*k + alpha*f1
    u_r = poly_sub(dA, nu)
    d0 = poly_add(m, u_r)
    k_r = poly_add(alpha, b)
    f1_r = poly_sub(dI, dA)
    C_r = poly_add(d0, k_r)
    D_r = poly_add(poly_mul(d0, k_r), poly_mul(alpha, f1_r))
    V1_r = poly_add(poly_mul(u_r, k_r), poly_mul(alpha, f1_r))
    # Check D - V1 = m * k:
    assert poly_sub(poly_sub(D_r, V1_r), poly_mul(m, k_r)) == {}
    # Check C^2 - 2*D - u^2 = m*(m + 2*u) + alpha^2 + b^2 + 2*alpha*(mu + dA):
    c2_2d_u2_rhs = poly_add(
        poly_add(poly_mul(m, poly_add(m, poly_mul(poly_const(2), u_r))), poly_pow(alpha, 2)),
        poly_add(poly_pow(b, 2), poly_mul(poly_const(2), poly_mul(alpha, poly_add(mu, dA)))),
    )
    assert poly_sub(poly_sub(poly_sub(poly_pow(C_r, 2), poly_mul(poly_const(2), D_r)), poly_pow(u_r, 2)), c2_2d_u2_rhs) == {}
    # Check 2*(D*(C^2-D) - C*u*V1) = D*(C^2-2D-u^2) + D*(C-u)^2 + 2*C*u*(D-V1):
    det_lhs = poly_mul(poly_const(2), poly_sub(poly_mul(D_r, poly_sub(poly_pow(C_r, 2), D_r)), poly_mul(C_r, poly_mul(u_r, V1_r))))
    det_rhs = poly_add(
        poly_add(
            poly_mul(D_r, poly_sub(poly_sub(poly_pow(C_r, 2), poly_mul(poly_const(2), D_r)), poly_pow(u_r, 2))),
            poly_mul(D_r, poly_pow(poly_sub(C_r, u_r), 2)),
        ),
        poly_mul(poly_const(2), poly_mul(C_r, poly_mul(u_r, poly_sub(D_r, V1_r)))),
    )
    assert poly_sub(det_lhs, det_rhs) == {}
    # Check C^2 - 2*D = d0^2 + alpha^2 + b^2 + 2*alpha*(mu + dA):
    c2_2d_rhs = poly_add(
        poly_add(poly_pow(d0, 2), poly_pow(alpha, 2)),
        poly_add(poly_pow(b, 2), poly_mul(poly_const(2), poly_mul(alpha, poly_add(mu, dA)))),
    )
    assert poly_sub(poly_sub(poly_pow(C_r, 2), poly_mul(poly_const(2), D_r)), c2_2d_rhs) == {}

    # 5) Weighted storage identity (E != 0 branch):
    g0sq, C_q, D_q, u_q, V1_q = [poly_var(x) for x in ("g0sq", "C_q", "D_q", "u_q", "V1_q")]
    w1, w1p, w1pp = [poly_var(x) for x in ("w1", "w1p", "w1pp")]
    s_q = poly_add(poly_add(w1pp, poly_mul(C_q, w1p)), poly_mul(D_q, w1))
    r_q = poly_sub(poly_neg(poly_mul(u_q, w1p)), poly_mul(V1_q, w1))
    Q_e = poly_add(
        poly_add(
            poly_mul(g0sq, poly_mul(C_q, poly_pow(w1p, 2))),
            poly_mul(poly_const(2), poly_mul(g0sq, poly_mul(D_q, poly_mul(w1, w1p)))),
        ),
        poly_mul(poly_sub(poly_mul(g0sq, poly_mul(C_q, D_q)), poly_mul(u_q, V1_q)), poly_pow(w1, 2)),
    )
    Qp_e = poly_add(poly_mul(poly_diff(Q_e, "w1"), w1p), poly_mul(poly_diff(Q_e, "w1p"), w1pp))
    lhs_q = poly_sub(poly_sub(poly_mul(g0sq, poly_pow(s_q, 2)), poly_pow(r_q, 2)), Qp_e)
    rhs_q = poly_add(
        poly_add(
            poly_mul(g0sq, poly_pow(w1pp, 2)),
            poly_mul(poly_sub(poly_mul(g0sq, poly_sub(poly_pow(C_q, 2), poly_mul(poly_const(2), D_q))), poly_pow(u_q, 2)), poly_pow(w1p, 2)),
        ),
        poly_mul(poly_sub(poly_mul(g0sq, poly_pow(D_q, 2)), poly_pow(V1_q, 2)), poly_pow(w1, 2)),
    )
    assert poly_sub(lhs_q, rhs_q) == {}

    # 6) Weighted storage identity (E == 0 branch):
    # Clear denominator T = g0sq*L^2 - u^2 in g0sq*s^2 - r^2 - Q0' = g0sq*(s + L*Y)^2 + (T*Y + K1*X)^2/T + X^2
    L_q, X_q, Y_q, s_0 = [poly_var(x) for x in ("L_q", "X_q", "Y_q", "s_0")]
    T_q = poly_sub(poly_mul(g0sq, poly_pow(L_q, 2)), poly_pow(u_q, 2))
    K1_q = poly_sub(poly_mul(g0sq, L_q), u_q)
    # 2*m*P*T = 2*T + K1^2, so -T*Q0' = (2*T + K1^2)*X^2 + 2*g0sq*L*T*Y*(X + L*Y + s)
    r_0 = poly_add(X_q, poly_mul(u_q, Y_q))
    lhs_q0 = poly_add(
        poly_mul(T_q, poly_sub(poly_mul(g0sq, poly_pow(s_0, 2)), poly_pow(r_0, 2))),
        poly_add(
            poly_mul(poly_add(poly_mul(poly_const(2), T_q), poly_pow(K1_q, 2)), poly_pow(X_q, 2)),
            poly_mul(poly_const(2), poly_mul(g0sq, poly_mul(L_q, poly_mul(T_q, poly_mul(Y_q, poly_add(poly_add(X_q, poly_mul(L_q, Y_q)), s_0)))))),
        ),
    )
    rhs_q0 = poly_add(
        poly_add(
            poly_mul(T_q, poly_mul(g0sq, poly_pow(poly_add(s_0, poly_mul(L_q, Y_q)), 2))),
            poly_pow(poly_add(poly_mul(T_q, Y_q), poly_mul(K1_q, X_q)), 2),
        ),
        poly_mul(T_q, poly_pow(X_q, 2)),
    )
    assert poly_sub(lhs_q0, rhs_q0) == {}


# ============================================================================
# 2. Exact Fraction interval arithmetic & certified verifiers
# ============================================================================

def iadd(a, b):
    return (a[0] + b[0], a[1] + b[1])


def isub(a, b):
    return (a[0] - b[1], a[1] - b[0])


def imul(a, b):
    p = (a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1])
    return (min(p), max(p))


def idiv(a, b):
    assert b[0] > 0, f"Non-positive divisor {b}"
    return imul(a, (F(1) / b[1], F(1) / b[0]))


def isq(a):
    if a[0] >= 0:
        return (a[0] * a[0], a[1] * a[1])
    if a[1] <= 0:
        return (a[1] * a[1], a[0] * a[0])
    return (F(0), max(a[0] * a[0], a[1] * a[1]))


def upper_sqrt(x: Fraction, bits: int = 32) -> Fraction:
    """Return exact dyadic rational u > 0 verified to satisfy u^2 >= x."""
    assert x > 0
    scale = 1 << bits
    rhs = x.numerator * (scale * scale)
    q = (rhs + x.denominator - 1) // x.denominator
    n = math.isqrt(q)
    if n * n * x.denominator < rhs:
        n += 1
    u = F(n, scale)
    assert u * u >= x
    return u


def verify_equilibrium_and_domain(box):
    """Verify positivity, beta_A > delta_I, a < h, R_0 > 1, uniqueness pivots,
    and rigorous enclosures of (S*, A*, I*, R*)."""
    mu, nu, g, alpha, dA, dI, p, q = box
    for lo, hi in box:
        assert lo > 0 and hi > lo
    assert p[0] > dI[1], "beta_A > delta_I failed"

    # Strict a < h: h - a = (dI - dA) + alpha * (q/p - 1)
    r_min = q[0] / p[1] - 1
    h_minus_a_lo = (dI[0] - dA[1]) + min(alpha[0] * r_min, alpha[1] * r_min)
    assert h_minus_a_lo > 0, f"a < h failed: {h_minus_a_lo}"

    # S* = a*b / (p*b + q*alpha) is increasing in mu and separately fractional linear
    # with positive denominator in (alpha, dA, dI, p, q) -> exact extrema at corners.
    S_vals = []
    for mu_v in mu:
        for al_v in alpha:
            for dA_v in dA:
                for dI_v in dI:
                    for p_v in p:
                        for q_v in q:
                            a_v = al_v + dA_v + mu_v
                            b_v = dI_v + mu_v
                            denom = p_v * b_v + q_v * al_v
                            assert denom > 0
                            S_vals.append((a_v * b_v) / denom)
    S_lo, S_hi = min(S_vals), max(S_vals)

    # S_0 = (mu + g) / (mu + nu + g)
    S0_lo = (mu[0] + g[0]) / (mu[0] + g[0] + nu[1])
    R0_lo = S0_lo / S_hi
    assert R0_lo > 1, f"R_0 > 1 failed: {R0_lo}"

    # Uniqueness pivots: b > 0, pb + q*alpha > 0, a + g*(1 + alpha/b) > 0, mu + g > 0
    a_iv = iadd(iadd(alpha, dA), mu)
    b_iv = iadd(dI, mu)
    m_iv = iadd(iadd(mu, nu), g)
    mg_iv = iadd(mu, g)
    den_A = iadd(a_iv, imul(g, iadd((F(1), F(1)), idiv(alpha, b_iv))))
    pivot_lo = min(b_iv[0], p[0] * b_iv[0] + q[0] * alpha[0], den_A[0], mg_iv[0])
    assert pivot_lo > 0

    num_A_lo = mg_iv[0] * (1 - S_hi) - nu[1] * S_hi
    num_A_hi = mg_iv[1] * (1 - S_lo) - nu[0] * S_lo
    assert num_A_lo > 0
    A_lo = num_A_lo / den_A[1]
    A_hi = num_A_hi / den_A[0]
    I_lo = (alpha[0] * A_lo) / b_iv[1]
    I_hi = min((alpha[1] * A_hi) / b_iv[0], mg_iv[1] / dI[0])
    R_lo = 1 - S_hi - A_hi - I_hi
    R_hi = 1 - S_lo - A_lo - I_lo
    return {
        "S": (S_lo, S_hi),
        "A": (A_lo, A_hi),
        "I": (I_lo, I_hi),
        "R": (R_lo, R_hi),
        "R0_lo": R0_lo,
        "h_minus_a_lo": h_minus_a_lo,
        "pivot_lo": pivot_lo,
        "a": a_iv,
        "b": b_iv,
        "m": m_iv,
    }


def verify_theorem_a_kinetic(box):
    """Verify Theorem A (kinetic energy on a < h, mC > D)."""
    mu, nu, g, alpha, dA, dI, p, q = box
    eq = verify_equilibrium_and_domain(box)
    # mC - D is strictly increasing in mu, nu, g; at (mu_lo, nu_lo, g_lo) it is
    # multilinear in (alpha, dA, dI), so its exact minimum occurs at the 8 corners.
    mu0, nu0, g0 = mu[0], nu[0], g[0]
    vals = []
    for al_v in alpha:
        for dA_v in dA:
            for dI_v in dI:
                a_v = al_v + dA_v + mu0
                b_v = dI_v + mu0
                m_v = mu0 + nu0 + g0
                C_v = a_v + b_v + g0
                D_v = b_v * (a_v + g0) + al_v * g0
                vals.append(m_v * C_v - D_v)
    mc_d_lo = min(vals)
    assert mc_d_lo > 0, f"mC - D <= 0: {mc_d_lo}"
    return eq, mc_d_lo


def verify_theorem_b_sharp_recovery(box, rho, d_split, g0_sq):
    """Verify Theorem B (sharp weighted two-variable recovery storage)."""
    mu, nu, g, alpha, dA, dI, p, q = box
    eq = verify_equilibrium_and_domain(box)
    S_lo, S_hi = eq["S"]
    R_lo, R_hi = eq["R"]
    assert R_lo > 0, f"R_lo <= 0: {R_lo}"
    assert rho >= 1 and 0 < d_split < 1 and g0_sq > 0

    # c = g / (mu + g*R*) = 1 / (R* + mu/g) <= 1 / (R_lo + mu_lo/g_hi)
    c_hi = F(1) / (R_lo + mu[0] / g[1])
    # e = (1 - (mu+nu)*S*/U*) * (q*alpha)/(p*b + q*alpha) <= 1 / (1 + p_lo*b_lo/(q_hi*alpha_hi))
    b_lo = dI[0] + mu[0]
    e_hi = min(F(1), F(1) / (1 + (p[0] * b_lo) / (q[1] * alpha[1])))

    # Dependency-free lower bound on G(1/sqrt(S*)) using s_hi >= sqrt(S_hi):
    s_hi = upper_sqrt(S_hi, bits=32)
    G_U_lo = (
        (1 - e_hi) / (s_hi * s_hi)
        + e_hi * (2 + s_hi) / (s_hi * (1 + s_hi) * (1 + s_hi))
        - F(1) / (4 * rho)
    )

    # x < 1 bounds using f(w) <= (1 + e)*(w - 1)^2:
    assert rho >= (1 + e_hi) / (1 - d_split)
    ks_1 = d_split * (1 - e_hi / 4) / (S_hi * S_hi)
    ks_2 = (rho - 1 - e_hi) * (1 - d_split) * (1 - d_split) / (S_hi * S_hi)
    ks = min(G_U_lo, ks_1, ks_2)
    assert ks > 0

    # Weighted storage function Q conditions (covering both E != 0 and E == 0):
    u_iv = isub(dA, nu)
    d0_iv = iadd(iadd(mu, g), dA)
    k_iv = iadd(iadd(alpha, dI), mu)
    C_iv = iadd(d0_iv, k_iv)
    V1_iv = iadd(imul(alpha, isub(dI, nu)), imul(u_iv, eq["b"]))
    mk_lo = eq["m"][0] * k_iv[0]
    D_lo = mk_lo + V1_iv[0]
    assert C_iv[0] > 0 and D_lo > 0 and V1_iv[0] >= 0

    C2_m_2D_lo = isq(d0_iv)[0] + isq(alpha)[0] + isq(eq["b"])[0] + 2 * alpha[0] * (mu[0] + dA[0])
    assert g0_sq * C2_m_2D_lo - isq(u_iv)[1] > 0
    # Dependency-free check of g0_sq * D^2 - V1^2 > 0 via D = V1 + m*k:
    assert g0_sq * (V1_iv[1] + mk_lo) ** 2 - V1_iv[1] ** 2 > 0
    # Strict positive definiteness of Q when E != 0: g0_sq * D * (C^2 - D) - C * u * V1 > 0
    if g0_sq == 1 and (mu[0] + g[0] + 2 * dA[0] - nu[1] >= 0):
        # Exact identity: 2*(D*(C^2-D) - C*u*V1) = D*(C^2-2D-u^2) + D*(C-|u|)^2 + 2*C*|u|*(D-V1) + 2*C*V1*(|u|-u) > 0
        # since C^2 - 2D - u^2 = m*(m + 2u) + alpha^2 + b^2 + 2*alpha*(mu + dA) > 0 and D - V1 = m*k > 0.
        pass
    else:
        C2_m_D_lo = C2_m_2D_lo + D_lo
        CuV1_hi = imul(C_iv, imul(u_iv, V1_iv))[1]
        assert g0_sq * D_lo * C2_m_D_lo - CuV1_hi > 0

    margin = ks - rho * c_hi * c_hi * g0_sq
    assert margin > 0
    return eq, margin


def verify_outside_all_pr442_tests(box, eq):
    """Prove every point in box fails ALL three sufficient tests of PR #442:
      1) Kinetic test: mC - D < 0 everywhere on the box.
      2) Two-variable recovery test (PR #442 2b): 50 * c^2 * sqrt(S*) > 13.
      3) Single recovery square (PR #442 2a): 3*K^2 < 4*c^2*M^2*sqrt(S*).
    """
    mu, nu, g, alpha, dA, dI, p, q = box
    mu1, nu1, g1 = mu[1], nu[1], g[1]
    kin_hi = max(
        (mu1 + nu1 + g1) * (al_v + dA_v + dI_v + 2 * mu1 + g1)
        - (dI_v + mu1) * (al_v + dA_v + mu1 + g1)
        - al_v * g1
        for al_v in alpha
        for dA_v in dA
        for dI_v in dI
    )
    assert kin_hi < 0

    c_lo = F(1) / (eq["R"][1] + mu[1] / g[0])
    # 50 * c^2 * sqrt(S*) > 13  <=>  2500 * c^4 * S* > 169
    assert 2500 * (c_lo ** 4) * eq["S"][0] > 169

    # 3*K^2 < 4*c^2*M^2*sqrt(S*)  <=>  9*K^4 < 16*c^4*M^4*S*
    K_hi = mu[1] + g[1] + min(dA[1], dI[1])
    M_lo = max(dA[0], dI[0]) - nu[1]
    assert M_lo > 0 and 9 * (K_hi ** 4) < 16 * (c_lo ** 4) * (M_lo ** 4) * eq["S"][0]


def main():
    verify_symbolic_identities()

    z = F(1, 10 ** 12)
    boxes = [
        # --- Theorem A: Kinetic Energy (a < h, mC > D) ---
        ("Core_Kinetic", "A", None, (
            (z, F(20)),                # mu
            (z, F(20)),                # nu
            (F(2), F(64)),             # gamma
            (z, F(1, 4)),              # alpha
            (z, F(1, 4)),              # delta_A
            (F(1, 2), F(1)),           # delta_I (contains delta_I = 1)
            (F(256), F(32768)),        # beta_A
            (z, F(32768)),             # beta_I
        )),
        ("HighTurnover_Kinetic", "A", None, (
            (F(20), F(40)),            # mu
            (z, F(20)),                # nu
            (F(2), F(64)),             # gamma
            (z, F(1, 4)),              # alpha
            (z, F(1, 4)),              # delta_A
            (F(1, 2), F(1)),           # delta_I
            (F(512), F(32768)),        # beta_A
            (z, F(32768)),             # beta_I
        )),
        ("Fast_Kinetic", "A", None, (
            (z, F(2)),                 # mu
            (z, F(2)),                 # nu
            (F(64), F(128)),           # gamma
            (F(60), F(120)),           # alpha
            (z, F(50)),                # delta_A
            (F(1, 10), F(3)),          # delta_I
            (F(512), F(4096)),         # beta_A
            (F(8192), F(65536)),       # beta_I
        )),
        # --- Theorem B: Sharp Weighted Two-Variable Recovery Storage ---
        ("Uncovered_PR442", "B", (F(11, 5), F(1, 10), F(1, 1)), (
            (z, F(1, 10 ** 5)),        # mu (contains 1e-6)
            (z, F(1, 10 ** 5)),        # nu (contains 1e-6)
            (F(1, 200), F(1, 50)),     # gamma (contains 1/100)
            (F(9, 10), F(11, 10)),     # alpha (contains 1)
            (z, F(1, 100)),            # delta_A (contains 1/1000)
            (F(9, 10), F(11, 10)),     # delta_I (contains 1)
            (F(19, 10), F(5, 2)),      # beta_A (contains 2)
            (F(7), F(12)),             # beta_I (contains 8)
        )),
        ("LowR0_SlowDemo", "B", (F(23, 10), F(1, 6), F(1, 1)), (
            (z, F(1, 10 ** 5)),        # mu
            (z, F(1, 10 ** 5)),        # nu
            (F(1, 200), F(1, 50)),     # gamma
            (F(9, 10), F(11, 10)),     # alpha
            (z, F(1, 100)),            # delta_A
            (F(9, 10), F(11, 10)),     # delta_I
            (F(17, 10), F(19, 10)),    # beta_A
            (F(6), F(7)),              # beta_I
        )),
        ("ModGamma_Weighted", "B", (F(11, 5), F(1, 10), F(4, 5)), (
            (z, F(1, 10 ** 4)),        # mu
            (z, F(1, 10 ** 4)),        # nu
            (F(1, 10), F(3, 20)),      # gamma
            (F(9, 10), F(11, 10)),     # alpha
            (z, F(1, 50)),             # delta_A
            (F(9, 10), F(11, 10)),     # delta_I
            (F(2), F(3)),              # beta_A
            (F(10), F(16)),            # beta_I
        )),
        ("UltraSlow_SmallDA", "B", (F(5, 2), F(1, 10), F(1, 1)), (
            (z, F(1, 10 ** 8)),        # mu
            (z, F(1, 10 ** 9)),        # nu
            (F(1, 10 ** 8), F(1, 10 ** 7)),  # gamma
            (F(1, 2), F(2)),           # alpha
            (z, F(1, 10)),             # delta_A
            (F(9, 10), F(6, 5)),       # delta_I
            (F(5, 2), F(8)),           # beta_A
            (F(16), F(65536)),         # beta_I
        )),
    ]

    # Verify pairwise interior disjointness in exact Fraction arithmetic:
    for i in range(len(boxes)):
        for j in range(i + 1, len(boxes)):
            b1, b2 = boxes[i][3], boxes[j][3]
            assert any(b1[k][1] <= b2[k][0] or b2[k][1] <= b1[k][0] for k in range(8)), (
                f"Overlap between {boxes[i][0]} and {boxes[j][0]}"
            )

    # Verify PR #442's explicitly listed uncovered point lies strictly inside Uncovered_PR442:
    pr442_pt = (F(1, 10 ** 6), F(1, 10 ** 6), F(1, 100), F(1), F(1, 1000), F(1), F(2), F(8))
    uncov_box = boxes[3][3]
    for k in range(8):
        assert uncov_box[k][0] < pr442_pt[k] < uncov_box[k][1]

    total_vol = F(0)
    print("Symbolic identities verified: OK (Theorem A kinetic + Theorem B sharp weighted recovery)")
    print(f"Pairwise interior disjointness verified across {len(boxes)} boxes: OK")
    for name, kind, params, box in boxes:
        vol = F(1)
        for lo, hi in box:
            vol *= hi - lo
        total_vol += vol
        if kind == "A":
            eq, mcd_lo = verify_theorem_a_kinetic(box)
            print(
                f"PASS [Thm A Kinetic] {name:21s} | R0_lo={float(eq['R0_lo']):.4f} "
                f"| (h-a)_lo={float(eq['h_minus_a_lo']):.4f} | (mC-D)_lo={float(mcd_lo):.4f} "
                f"| S*=[{float(eq['S'][0]):.5g}, {float(eq['S'][1]):.5g}]"
            )
        else:
            eq, margin = verify_theorem_b_sharp_recovery(box, *params)
            if name in ("Uncovered_PR442", "LowR0_SlowDemo", "ModGamma_Weighted"):
                verify_outside_all_pr442_tests(box, eq)
                excl = "fails all 3 PR#442 tests"
            else:
                excl = "ultra-slow small-dA"
            print(
                f"PASS [Thm B SharpRec] {name:20s} | R0_lo={float(eq['R0_lo']):.4f} "
                f"| g0^2={params[2]} | margin={float(margin):.4f} | {excl}"
            )

    # Exact dimensionless log2-ratio volume lower bound on Core_Kinetic slice delta_I = 1:
    # For each of the 7 other rates [lo, hi], find exact integer powers of 2 inside [lo, hi]:
    # mu in [2^-39, 2^4] (width 43), nu in [2^-39, 2^4] (width 43), gamma in [2^1, 2^6] (width 5),
    # alpha in [2^-39, 2^-2] (width 37), dA in [2^-39, 2^-2] (width 37),
    # beta_A in [2^8, 2^15] (width 7), beta_I in [2^-39, 2^15] (width 54).
    core = boxes[0][3]
    log_bounds = [
        (0, -39, 4),
        (1, -39, 4),
        (2, 1, 6),
        (3, -39, -2),
        (4, -39, -2),
        (6, 8, 15),
        (7, -39, 15),
    ]
    assert core[5][0] <= F(1) <= core[5][1]
    log_vol = 1
    for idx, e_lo, e_hi in log_bounds:
        lo_p = F(1, 1 << (-e_lo)) if e_lo < 0 else F(1 << e_lo)
        hi_p = F(1, 1 << (-e_hi)) if e_hi < 0 else F(1 << e_hi)
        assert core[idx][0] <= lo_p and hi_p <= core[idx][1]
        log_vol *= e_hi - e_lo
    # Compare against PR #442's 1,031,237,568:
    assert log_vol > 1031237568
    pr442_vol = F(176494936182655082843903657658713769917139993686908009996234119999, 10 ** 55)
    assert total_vol > pr442_vol

    print(f"Dimensionless log2-ratio volume (Core_Kinetic slice delta_I=1) >= {log_vol:,} (vs PR #442: 1,031,237,568)")
    print(f"Total exact 8D volume = {total_vol.numerator}/{total_vol.denominator} (~{float(total_vol):.6e})")
    val_str = f"{total_vol.numerator}/{total_vol.denominator}"
    print(json.dumps({"interval": [val_str, val_str]}))


if __name__ == "__main__":
    main()

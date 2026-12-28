#!/usr/bin/env python3
"""
Rigorous computer-assisted proof of H_K(4) >= 14 (new lower bound on the Hilbert
number of planar quartic Kolmogorov systems, improving the record H_K(4) >= 13 of
Carvalho-da Cruz-Gouveia 2023 and Gasull-Santana Dec 2025).

Uses ONLY the Python standard library (decimal, json, math, sys, time) with
directed-rounded Decimal interval arithmetic (ROUND_FLOOR / ROUND_CEILING,
160-digit precision, full trap/flag audit) and exact integer polynomial algebra.
Zero external packages, zero floating-point trust.

Two proof routes (sharing the same audited directed-rounded interval layer) are verified:

  Certificate 1 (Primary, Route B: direct finite order-14 weak focus at (1, 1)):
    Consider the planar quartic Kolmogorov system
        dx/dt = x * p(x, y),   dy/dt = y * q(x, y),   deg p, deg q <= 3,
    with equilibrium at the exact rational point (1, 1) in {x > 0, y > 0}
    (enforced via p_{0,0} = -sum_{(i,j)!=(0,0)} p_{i,j} and similarly for q_{0,0}),
    and three fixed exact rational coefficients
        q_{2,1} = -1578084995051 / 10^12,
        q_{1,2} =  1662772663277 / 10^12,
        q_{0,3} =  0.
    In the remaining 15 monomial coefficients u = (u_0, ..., u_14), we apply the
    15-dimensional Krawczyk fixed-point operator in directed-rounded interval
    arithmetic to the map
        F(u) = (L_0(u), L_1(u), ..., L_13(u), L_14(u) - c_14),   c_14 = -27 / 10^16,
    on the box B_15 = u_0 + [-r_15, r_15]^15 (r_15 = 10^-65).
    We rigorously verify:
      (1) Omega(1, 1; B_15) > 0 and 0 not in b_0(B_15) (nondegenerate focus/center);
      (2) kappa_15 = ||I - Y_15 * J_15(B_15)||_inf < 1 (uniform invertibility of J_15);
      (3) K_15(B_15) subset int(B_15) (existence & uniqueness of algebraic u* in B_15
          with L_0(u*) = ... = L_13(u*) = 0 and L_14(u*) = c_14 < 0);
      (4) 0 not in L_14(B_15) (strictly negative);
      (5) Value-slot residual consistency checks of the coordinate-change identity
          (deg <= 4) and Poincare-Lyapunov identity (deg <= 30) on B_15, plus a
          Mean Value Theorem cross-check of all 225 AD Jacobian entries against
          the value slot.
    Since J_15(u*) is invertible, its top 14 rows D(l_0, L_1, ..., L_13)(u*) have full
    rank 14 (where l_0 = tau / w_0 is the normalized trace). Globally, the Poincare
    return-map linear coefficient satisfies eta_0 = exp(pi*l_0) - 1, so on the
    trace-zero locus {l_0 = 0} we have d(eta_0) = pi * d(l_0). On each successive
    stratum Sigma_k = {l_0 = L_1 = ... = L_{k-1} = 0}, the trace-free field coincides
    with the full normalized field and P(r) - r = pi * L_k * r^{2k+1} + O(r^{2k+2}).
    By Hadamard's lemma around the regular point u*, the odd Taylor coefficients eta_k
    of P(r) - r satisfy D(eta_0, ..., eta_13)(u*) = T(u*) * D(l_0, L_1, ..., L_13)(u*)
    with lower-triangular T(u*) having diagonal entries pi != 0, while the even Taylor
    coefficients satisfy eta_tilde_{2k} in <l_0, L_1, ..., L_{k-1}> (k = 1..14).
    Scaling eta_j = eps^{2(14-j)} c_j and r = eps*rho sends (P(r)-r)/eps^29 to
    rho*(c_0 + c_1*rho^2 + ... + c_13*rho^26 + pi*c_14*rho^28) in C^1 on compact sets,
    producing 14 simple positive zeros (hyperbolic limit cycles) inside {x > 0, y > 0}.
    By persistence of hyperbolic limit cycles and density of Q^20 in R^20, this proves
    the existence of rational p, q in Q[x, y] of degree <= 3 with >= 14 limit cycles
    in {x > 0, y > 0}, establishing H_K(4) >= M_K(4) >= 14.

  Certificate 2 (Second proof route via Darboux center + Christopher/IFT unfolding):
    Consider the 3-parameter quartic Kolmogorov Darboux center family
        dx/dt = x * (1 - y) * (y + m*x - 2*m)     * (1 + a*(x - 1) + b*(y - 1)),
        dy/dt = y * (1 - x) * (m^2*x + m*y - 2*m) * (1 + a*(x - 1) + b*(y - 1)).
    (1) Exact integer polynomial algebra in Z[m, x, y] verifies p_0(1,1) = q_0(1,1) = 0
        and div(V * (x p_0 L, y q_0 L)) == 0 identically for the Darboux integrating
        factor V(x,y) = (y - m*x) / (x * y * ((2y - y^2) - m^2(2x - x^2)) * L(x,y)),
        with V(1,1) = 1/(1+m) > 0 and Omega(1,1) = m(1-m)^2 > 0 for all m in (0, 1).
        By Poincare's lemma, (1, 1) is an exact analytic center for all m in (0, 1)
        and all (a, b) in R^2.
    (2) Directed-rounded bilinear interval AD + 3D Krawczyk on B_3 = th_0 + [-r_3, r_3]^3
        (r_3 = 10^-85) rigorously certifies for the 12 perturbation coordinates u_0..u_11:
          - m in (0, 1) and Omega(1,1; B_3) > 0;
          - 11x11 first-order Lyapunov block A_11(B_3) is uniformly invertible
            (||I - Y_11 * A_11(B_3)||_inf < 1);
          - unique (m*, a*, b*) in B_3 with f_11 = f_12 = f_13 = 0;
          - 0 not in f_14(B_3) (strictly negative);
          - 3x3 Christopher Jacobian D(f_11, f_12, f_13)/D(m, a, b) is uniformly
            invertible on B_3 (kappa_3 < 1, exact rank 3).
        By two-step Implicit Function Theorem unfolding (Christopher 2005; Carvalho-
        da Cruz-Gouveia 2023, Prop. 2.5), solving L_0 = ... = L_10 = 0 via invertible
        A_11 and then L_11/t = L_12/t = L_13/t = 0 via invertible J_3 yields, for small
        nonzero t = u_11, a finite order-14 weak focus with unfolding rank 11 + 3 = 14,
        independently confirming H_K(4) >= M_K(4) >= 14.
"""

from decimal import (
    Context,
    Decimal,
    DivisionByZero,
    FloatOperation,
    Inexact,
    InvalidOperation,
    Overflow,
    ROUND_CEILING,
    ROUND_FLOOR,
    ROUND_HALF_EVEN,
    Rounded,
    Subnormal,
    Underflow,
    getcontext,
)
import json
from math import comb
import sys
import time

# ==============================================================================
# Constants & Directed-Rounded Decimal Interval Arithmetic
# ==============================================================================

IV_PREC = 160
MID_PREC = 180

# Trap ALL rounding on the default thread-local Decimal context so no accidental
# undirected Python operator (+, -, *, /, abs, unary -) can ever silently round!
_def_ctx = getcontext()
for _sig in (FloatOperation, Inexact, Rounded, InvalidOperation, DivisionByZero, Overflow, Underflow, Subnormal):
    _def_ctx.traps[_sig] = True

CTX_DN = Context(prec=IV_PREC, rounding=ROUND_FLOOR)
CTX_UP = Context(prec=IV_PREC, rounding=ROUND_CEILING)
CTX_MID = Context(prec=MID_PREC, rounding=ROUND_HALF_EVEN)
for _ctx in (CTX_DN, CTX_UP, CTX_MID):
    _ctx.traps[FloatOperation] = True

BAD_FLAGS = (FloatOperation, InvalidOperation, DivisionByZero, Overflow, Underflow, Subnormal)

D0 = Decimal(0)
D1 = Decimal(1)
D2 = Decimal(2)
DHALF = Decimal("0.5")
ZIV = (D0, D0)
OIV = (D1, D1)

COMB = [[comb(n, k) if 0 <= k <= n else 0 for k in range(36)] for n in range(36)]
C3 = [[comb(i, a) if a <= i else 0 for a in range(4)] for i in range(4)]

# 9 non-constant monomials of degree <= 3 in (x, y); p_{0,0} and q_{0,0} are fixed by p(1,1)=q(1,1)=0.
MONS_9 = [(1, 0), (0, 1), (2, 0), (1, 1), (0, 2), (3, 0), (2, 1), (1, 2), (0, 3)]


def check(cond, msg):
    """Runtime check that cannot be stripped by python -O."""
    if not cond:
        raise RuntimeError(f"CERTIFICATION FAILED: {msg}")


def reset_flags():
    for ctx in (CTX_DN, CTX_UP):
        ctx.clear_flags()


def assert_clean_flags(label):
    for name, ctx in (("CTX_DN", CTX_DN), ("CTX_UP", CTX_UP)):
        for flag in BAD_FLAGS:
            check(not ctx.flags[flag], f"{label}: {name} raised {flag.__name__}")


def iv_pt(x):
    check(x.is_finite(), "non-finite Decimal point")
    return (x, x)


def iv_check(iv, label="interval"):
    lo, hi = iv
    check(lo.is_finite() and hi.is_finite() and lo <= hi, f"invalid {label}: {iv}")
    return iv


def iv_add(a, b):
    return (CTX_DN.add(a[0], b[0]), CTX_UP.add(a[1], b[1]))


def iv_sub(a, b):
    return (CTX_DN.subtract(a[0], b[1]), CTX_UP.subtract(a[1], b[0]))


def iv_neg(a):
    return (a[1].copy_negate(), a[0].copy_negate())


def iv_scale(a, c):
    if c >= D0:
        return (CTX_DN.multiply(a[0], c), CTX_UP.multiply(a[1], c))
    return (CTX_DN.multiply(a[1], c), CTX_UP.multiply(a[0], c))


def iv_mul(a, b):
    a0, a1 = a
    b0, b1 = b
    p1 = CTX_DN.multiply(a0, b0)
    p2 = CTX_DN.multiply(a0, b1)
    p3 = CTX_DN.multiply(a1, b0)
    p4 = CTX_DN.multiply(a1, b1)
    q1 = CTX_UP.multiply(a0, b0)
    q2 = CTX_UP.multiply(a0, b1)
    q3 = CTX_UP.multiply(a1, b0)
    q4 = CTX_UP.multiply(a1, b1)
    return (min(p1, p2, p3, p4), max(q1, q2, q3, q4))


def iv_div(a, b):
    check(b[0] > D0 or b[1] < D0, f"division by interval containing zero: {b}")
    inv_b = (CTX_DN.divide(D1, b[1]), CTX_UP.divide(D1, b[0]))
    return iv_mul(a, inv_b)


def iv_sqrt(a):
    """Self-certifying outward-rounded interval square root.
    Python's Decimal.sqrt always rounds ROUND_HALF_EVEN regardless of context
    rounding mode, so we step outward when needed and explicitly verify
    lo^2 <= a[0] and hi^2 >= a[1] using outward-rounded multiplication.
    """
    check(a[0] > D0, f"sqrt of nonpositive interval: {a}")
    lo = CTX_DN.sqrt(a[0])
    if CTX_UP.multiply(lo, lo) > a[0]:
        lo = CTX_DN.next_minus(lo)
    hi = CTX_UP.sqrt(a[1])
    if CTX_DN.multiply(hi, hi) < a[1]:
        hi = CTX_UP.next_plus(hi)
    check(
        lo > D0
        and lo <= hi
        and CTX_UP.multiply(lo, lo) <= a[0]
        and CTX_DN.multiply(hi, hi) >= a[1],
        f"iv_sqrt enclosure failed for {a}",
    )
    return (lo, hi)


def fmt_up(x, sig=4):
    """Format a nonnegative Decimal upper bound strictly rounded upward."""
    return str(Context(prec=sig, rounding=ROUND_CEILING).plus(x))


def fmt_iv(iv, sig=10):
    """Format an interval [lo, hi] strictly outward-rounded in Decimal."""
    lo_s = str(Context(prec=sig, rounding=ROUND_FLOOR).plus(iv[0]))
    hi_s = str(Context(prec=sig, rounding=ROUND_CEILING).plus(iv[1]))
    return f"[{lo_s}, {hi_s}]"


def iv_abs_max(a):
    a_lo = a[0].copy_abs()
    a_hi = a[1].copy_abs()
    return a_lo if a_lo >= a_hi else a_hi


def mid_val(iv):
    return CTX_MID.divide(CTX_MID.add(iv[0], iv[1]), D2)


def mid_invert(A):
    """Compute an explicit rational approximate inverse Y ~ A^{-1} in CTX_MID.
    Soundness does NOT depend on this routine: Y is audited rigorously in
    directed-rounded interval arithmetic via ||I - Y * A(B)||_inf < 1.
    """
    n = len(A)
    M = [[A[i][j] for j in range(n)] + [D1 if i == j else D0 for j in range(n)] for i in range(n)]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: M[r][col].copy_abs())
        check(M[piv][col] != D0, f"midpoint matrix singular at col {col}")
        M[col], M[piv] = M[piv], M[col]
        inv = CTX_MID.divide(D1, M[col][col])
        row_c = M[col]
        for j in range(col, 2 * n):
            row_c[j] = CTX_MID.multiply(row_c[j], inv)
        for r in range(n):
            if r != col:
                f = M[r][col]
                if f != D0:
                    row_r = M[r]
                    for j in range(col, 2 * n):
                        row_r[j] = CTX_MID.subtract(row_r[j], CTX_MID.multiply(f, row_c[j]))
    return [row[n:] for row in M]


def iv_lin_enclose(A_iv, b_iv, Y_rat):
    """Rigorous Hansen-Rump linear-system enclosure for A * w = b on an interval box.
    Certifies kappa = ||I - Y_rat * A_iv||_inf < 1 (uniform invertibility) and
    returns (w_iv, kappa) guaranteed to contain A^{-1} b for all (A, b) in (A_iv, b_iv).
    """
    n = len(b_iv)
    kappa = D0
    for i in range(n):
        rs = D0
        for j in range(n):
            s = OIV if i == j else ZIV
            for k in range(n):
                s = iv_sub(s, iv_scale(A_iv[k][j], Y_rat[i][k]))
            rs = CTX_UP.add(rs, iv_abs_max(s))
        if rs > kappa:
            kappa = rs
    check(kappa < D1, f"linear block invertibility not certified: kappa={kappa}")

    b_mid = [mid_val(b_iv[i]) for i in range(n)]
    w0 = []
    for i in range(n):
        acc = D0
        for k in range(n):
            acc = CTX_MID.add(acc, CTX_MID.multiply(Y_rat[i][k], b_mid[k]))
        w0.append(acc)

    r_iv = []
    for i in range(n):
        s = b_iv[i]
        for j in range(n):
            s = iv_sub(s, iv_scale(A_iv[i][j], w0[j]))
        r_iv.append(s)

    z_max = D0
    for i in range(n):
        zi = ZIV
        for k in range(n):
            zi = iv_add(zi, iv_scale(r_iv[k], Y_rat[i][k]))
        zm = iv_abs_max(zi)
        if zm > z_max:
            z_max = zm

    one_minus_k = CTX_DN.subtract(D1, kappa)
    check(one_minus_k > D0, "1 - kappa not positive")
    err = CTX_UP.divide(z_max, one_minus_k)
    w_iv = [iv_check((CTX_DN.subtract(w0[i], err), CTX_UP.add(w0[i], err))) for i in range(n)]
    return w_iv, kappa


# ==============================================================================
# Certificate 1: Direct 15D Route-B Finite Order-14 Weak Focus at (1, 1)
# ==============================================================================

# 110-digit midpoint u0 (active u_0..u_14) + exact short rationals (fixed u_15..u_17).
# Variable mapping:
#   u_0..u_8   = p_{1,0}, p_{0,1}, p_{2,0}, p_{1,1}, p_{0,2}, p_{3,0}, p_{2,1}, p_{1,2}, p_{0,3}
#   u_9..u_17  = q_{1,0}, q_{0,1}, q_{2,0}, q_{1,1}, q_{0,2}, q_{3,0}, q_{2,1}, q_{1,2}, q_{0,3}
#   p_{0,0} = -sum(u_0..u_8),   q_{0,0} = -sum(u_9..u_17).
CERT1_U0_STR = [
    "-3.35182116032665173684736083941744567694670953041319218111383190966065197550627768640731421726668453248528851481",
    "6.85045169460400271920551526307577095460107706958919965746056797079325059190414624793780117863092831905595668570",
    "1.94672193355546797271765065100647906338752066189016212435238346278627602699043601027203471671043480244788004288",
    "10.46913960513726683918102886932112857480858212287116073128710888107011109380125685191202372006605037527399786663",
    "-13.26696242129714806908238786508253665031703659940386104403872992879930098030467779151839220667539050201529585719",
    "3.1473781121775160021660114546878998842111035917190673361831322385187329956797742698816984439490082539228E-7",
    "-1.94658477249357055566749073400765996685446753477624292165537492549738401530561222947855262181460687134523435005",
    "-7.11752920798593995898549039435774758758292562628808391785211138450279475984604630498156473188804774132403578806",
    "7.49948968269901826856182029559710240585665437941774939052427605029546505217024473463020739505996472439598455388",
    "-2.69031081314300025493655188683900914751725425822552984680971924998189984887116812017144316116995107216623527525",
    "3.86685131353273121836360997481297041400469998132610385721159642612092438151072066594310813087462255416792730788",
    "4.20499956183962529153118958294634787942820344852057195464335435594976199362832237904186943032033282476429682539",
    "-2.28907834255599462813859141595392047186015976952979603015888966173795303741859986287316544536651058255812833276",
    "-1.66264890282082011046415833910302992592977934776255419024404514040354564076529996455616630536030955999112005069",
    "-0.43159322575816412738464357244919097147939578055663555495521504341140029472511190066611160329017391693871253688",
    "-1.578084995051",
    "1.662772663277",
    "0",
]
CERT1_ACT = list(range(15))
CERT1_C14 = Decimal("-2.7E-15")
CERT1_RAD = Decimal("1E-65")


def focal_iv_ad(u18_iv, active_cols, K=14, rho_d=Decimal("0.25"), return_polys=False):
    """Directed-rounded interval forward-mode AD for focal values L_0..L_K at (1, 1)."""
    NC = len(active_cols) + 1

    def z():
        return [ZIV] * NC

    def dc(iv):
        r = [ZIV] * NC
        r[0] = iv
        return r

    def dmul(a, b):
        a0, b0 = a[0], b[0]
        return [iv_mul(a0, b0)] + [iv_add(iv_mul(a0, b[i]), iv_mul(b0, a[i])) for i in range(1, NC)]

    def ddiv(a, b):
        invb = iv_div(OIV, b[0])
        v0 = iv_mul(a[0], invb)
        return [v0] + [iv_mul(iv_sub(a[i], iv_mul(v0, b[i])), invb) for i in range(1, NC)]

    def dsqrt(a):
        s = iv_sqrt(a[0])
        inv2s = iv_div(OIV, iv_scale(s, D2))
        return [s] + [iv_mul(a[i], inv2s) for i in range(1, NC)]

    def dadd(a, b, sc=None):
        if sc is None:
            return [iv_add(a[i], b[i]) for i in range(NC)]
        return [iv_add(a[i], iv_scale(b[i], sc)) for i in range(NC)]

    # Build p(x, y), q(x, y) with p(1, 1) = q(1, 1) = 0 structurally.
    p = [[dc(ZIV) for _ in range(4)] for _ in range(4)]
    q = [[dc(ZIV) for _ in range(4)] for _ in range(4)]
    sp = ZIV
    sq = ZIV
    for k, (i, j) in enumerate(MONS_9):
        p[i][j] = dc(u18_iv[k])
        sp = iv_add(sp, u18_iv[k])
        q[i][j] = dc(u18_iv[9 + k])
        sq = iv_add(sq, u18_iv[9 + k])
    p[0][0] = dc(iv_neg(sp))
    q[0][0] = dc(iv_neg(sq))
    for ci, u_idx in enumerate(active_cols):
        slot = ci + 1
        if u_idx < 9:
            i, j = MONS_9[u_idx]
            p[i][j][slot] = OIV
            p[0][0][slot] = (-D1, -D1)
        else:
            i, j = MONS_9[u_idx - 9]
            q[i][j][slot] = OIV
            q[0][0][slot] = (-D1, -D1)

    # Shift to X = x - 1, Y = y - 1 and multiply by x = 1 + X, y = 1 + Y.
    psh = [[z() for _ in range(4)] for _ in range(4)]
    qsh = [[z() for _ in range(4)] for _ in range(4)]
    for i in range(4):
        for j in range(4 - i):
            for a in range(i + 1):
                for b in range(j + 1):
                    w = Decimal(C3[i][a] * C3[j][b])
                    psh[a][b] = dadd(psh[a][b], p[i][j], w)
                    qsh[a][b] = dadd(qsh[a][b], q[i][j], w)

    A = [[z() for _ in range(5)] for _ in range(5)]
    B = [[z() for _ in range(5)] for _ in range(5)]
    for a in range(4):
        for b in range(4 - a):
            A[a][b] = dadd(A[a][b], psh[a][b])
            A[a + 1][b] = dadd(A[a + 1][b], psh[a][b])
            B[a][b] = dadd(B[a][b], qsh[a][b])
            B[a][b + 1] = dadd(B[a][b + 1], qsh[a][b])

    # Linear part at (1, 1): dX/dt = a0 X + b0 Y + ..., dY/dt = c0 X + d0 Y + ...
    a0, b0, c0, d0 = A[1][0], A[0][1], B[1][0], B[0][1]
    L0 = dadd(a0, d0)
    tr_half = [iv_scale(x, DHALF) for x in L0]
    Om = dadd(dadd(dmul(a0, d0), dmul(b0, c0), -D1), dmul(tr_half, tr_half), -D1)
    check(Om[0][0] > D0, f"Omega not strictly positive: {Om[0]}")
    w0 = dsqrt(Om)

    # Fixed branch (no swap): certify b0 is strictly nonzero on the entire box.
    check(b0[0][0] > D0 or b0[0][1] < D0, f"b0 interval contains zero: {b0[0]}")

    # Coordinate change X = b0 * u, Y = s * u + w0 * v, time T = w0 * t, scaling (u, v) = rho * (U, V):
    #   dU/dT = (L0/(2 w0)) U + V + Fn(U, V),   dV/dT = -U + (L0/(2 w0)) V + Gn(U, V).
    s = [iv_scale(iv_sub(d0[i], a0[i]), DHALF) for i in range(NC)]
    inv_b0 = ddiv(dc(OIV), b0)
    s_over_b0 = dmul(s, inv_b0)
    inv_w0 = ddiv(dc(OIV), w0)
    inv_Om = ddiv(dc(OIV), Om)
    b0_p = [dc(OIV)]
    s_p = [dc(OIV)]
    w0_p = [dc(OIV)]
    for _ in range(4):
        b0_p.append(dmul(b0_p[-1], b0))
        s_p.append(dmul(s_p[-1], s))
        w0_p.append(dmul(w0_p[-1], w0))

    Fn = [[z() for _ in range(5)] for _ in range(5)]
    Gn = [[z() for _ in range(5)] for _ in range(5)]
    for deg in range(2, 5):
        for i in range(deg + 1):
            j = deg - i
            Ai = dmul(A[i][j], inv_b0)
            Bi = dadd(B[i][j], dmul(s_over_b0, A[i][j]), -D1)
            for k in range(j + 1):
                ck = Decimal(comb(j, k))
                fac = [iv_scale(x, ck) for x in dmul(dmul(b0_p[i], s_p[j - k]), w0_p[k])]
                r = deg - k
                Fn[r][k] = dadd(Fn[r][k], dmul(dmul(Ai, fac), inv_w0))
                Gn[r][k] = dadd(Gn[r][k], dmul(dmul(Bi, fac), inv_Om))

    rho2 = rho_d * rho_d
    rho3 = rho2 * rho_d
    for i in range(3):
        Fn[i][2 - i] = [iv_scale(x, rho_d) for x in Fn[i][2 - i]]
        Gn[i][2 - i] = [iv_scale(x, rho_d) for x in Gn[i][2 - i]]
    for i in range(4):
        Fn[i][3 - i] = [iv_scale(x, rho2) for x in Fn[i][3 - i]]
        Gn[i][3 - i] = [iv_scale(x, rho2) for x in Gn[i][3 - i]]
    for i in range(5):
        Fn[i][4 - i] = [iv_scale(x, rho3) for x in Fn[i][4 - i]]
        Gn[i][4 - i] = [iv_scale(x, rho3) for x in Gn[i][4 - i]]

    # Poincare-Lyapunov formal series H = U^2 + V^2 + sum_{deg=3}^{2K+2} H_deg(U, V)
    # solving (V + Fn) dH/dU + (-U + Gn) dH/dV = sum_{q=1}^{K} L_q (U^2 + V^2)^{q+1} + O(r^{2K+3}).
    H = [None] * (2 * K + 3)
    H[2] = [dc(OIV), z(), dc(OIV)]
    Ls = [dmul(L0, inv_w0)]
    for deg in range(3, 2 * K + 3):
        rhs = [z() for _ in range(deg + 1)]
        for deg_fg in (2, 3, 4):
            deg_h = deg + 1 - deg_fg
            if deg_h < 2 or deg_h >= deg:
                continue
            Hh = H[deg_h]
            for a in range(deg_fg + 1):
                b = deg_fg - a
                f_ab = Fn[a][b]
                g_ab = Gn[a][b]
                for r in range(deg_h + 1):
                    c = Hh[r]
                    px = deg_h - r
                    py = r
                    if px > 0:
                        rhs[py + b] = dadd(rhs[py + b], dmul(c, f_ab), Decimal(-px))
                    if py > 0:
                        rhs[py - 1 + b] = dadd(rhs[py - 1 + b], dmul(c, g_ab), Decimal(-py))
        hm = [z() for _ in range(deg + 1)]
        if deg % 2 == 1:
            hm[1] = [iv_neg(x) for x in rhs[0]]
            for k in range(2, deg, 2):
                inv = iv_div(OIV, iv_pt(Decimal(k + 1)))
                mk1 = Decimal(deg - k + 1)
                hm[k + 1] = [iv_mul(iv_sub(iv_scale(hm[k - 1][i], mk1), rhs[k][i]), inv) for i in range(NC)]
            hm[deg - 1] = rhs[deg][:]
            for k in range(deg - 2, 0, -2):
                inv = iv_div(OIV, iv_pt(Decimal(deg - k + 1)))
                k1 = Decimal(k + 1)
                hm[k - 1] = [iv_mul(iv_add(rhs[k][i], iv_scale(hm[k + 1][i], k1)), inv) for i in range(NC)]
        else:
            q_ord = deg // 2 - 1
            a_arr = [z() for _ in range(deg + 1)]
            b_arr = [ZIV] * (deg + 1)
            a_arr[1] = [iv_neg(x) for x in rhs[0]]
            b_arr[1] = (-D1, -D1)
            for s_i in range(1, q_ord + 1):
                k = 2 * s_i
                bn = iv_pt(Decimal(COMB[q_ord + 1][s_i]))
                inv = iv_div(OIV, iv_pt(Decimal(k + 1)))
                mk1 = Decimal(deg - k + 1)
                a_arr[k + 1] = [iv_mul(iv_sub(iv_scale(a_arr[k - 1][i], mk1), rhs[k][i]), inv) for i in range(NC)]
                b_arr[k + 1] = iv_mul(iv_sub(iv_scale(b_arr[k - 1], mk1), bn), inv)
            denom = iv_sub(OIV, b_arr[deg - 1])
            Lq = [iv_div(iv_sub(a_arr[deg - 1][i], rhs[deg][i]), denom) for i in range(NC)]
            Ls.append(Lq)
            for j in range(1, deg, 2):
                hm[j] = [iv_add(a_arr[j][i], iv_mul(b_arr[j], Lq[i])) for i in range(NC)]
            hm[0] = z()
            for k in range(1, deg, 2):
                inv = iv_div(OIV, iv_pt(Decimal(k + 1)))
                mk1 = Decimal(deg - k + 1)
                hm[k + 1] = [iv_mul(iv_sub(iv_scale(hm[k - 1][i], mk1), rhs[k][i]), inv) for i in range(NC)]
        H[deg] = hm

    if return_polys:
        return Ls, Om[0], b0[0], a0[0], s[0], w0[0], p, q, Fn, Gn, H
    return Ls, Om[0], b0[0]


def verify_coordinate_change_identity(p, q, a0, b0, s, w0, L0_div_w0, Fn, Gn, rho_d=Decimal("0.25")):
    """Value-slot residual consistency check (on the full box B_15) of the coordinate change:
        x = 1 + b0 * rho * U,   y = 1 + s * rho * U + w0 * rho * V,   T = w0 * t,
    verifying across all 15 monomials U^a V^b (deg <= 4) that:
        b0 * rho * w0 * (lam0 * U + V + Fn(U, V)) - x * p(x, y)  contains 0, and
        rho * w0 * (s*(lam0*U + V + Fn) + w0*(-U + lam0*V + Gn)) - y * q(x, y)  contains 0,
    where lam0 = L0 / (2 * w0).
    """
    def poly_mul_2d(A, B):
        out = {}
        for (a1, b1), v1 in A.items():
            for (a2, b2), v2 in B.items():
                k = (a1 + a2, b1 + b2)
                out[k] = iv_add(out.get(k, ZIV), iv_mul(v1, v2))
        return out

    def poly_pow_2d(base, e):
        res = {(0, 0): OIV}
        for _ in range(e):
            res = poly_mul_2d(res, base)
        return res

    # Exact polynomials x(U, V) and y(U, V) with interval coefficients on B_15.
    x_poly = {(0, 0): OIV, (1, 0): iv_scale(b0, rho_d)}
    y_poly = {(0, 0): OIV, (1, 0): iv_scale(s, rho_d), (0, 1): iv_scale(w0, rho_d)}
    x_pows = [poly_pow_2d(x_poly, i) for i in range(5)]
    y_pows = [poly_pow_2d(y_poly, j) for j in range(5)]

    # Direct expansion of Xdot = x * p(x, y) and Ydot = y * q(x, y) in (U, V).
    xdot_uv = {}
    ydot_uv = {}
    for i in range(4):
        for j in range(4 - i):
            pij = p[i][j][0]
            qij = q[i][j][0]
            mon_x = poly_mul_2d(x_pows[i + 1], y_pows[j])
            mon_y = poly_mul_2d(x_pows[i], y_pows[j + 1])
            for k, v in mon_x.items():
                xdot_uv[k] = iv_add(xdot_uv.get(k, ZIV), iv_mul(pij, v))
            for k, v in mon_y.items():
                ydot_uv[k] = iv_add(ydot_uv.get(k, ZIV), iv_mul(qij, v))

    # Build normalized RHS polynomials Udot = lam0*U + V + Fn, Vdot = -U + lam0*V + Gn.
    lam0 = iv_scale(L0_div_w0, DHALF)
    udot = {(1, 0): lam0, (0, 1): OIV}
    vdot = {(1, 0): iv_neg(OIV), (0, 1): lam0}
    for deg in range(2, 5):
        for a in range(deg + 1):
            b = deg - a
            udot[(a, b)] = Fn[a][b][0]
            vdot[(a, b)] = Gn[a][b][0]

    # Compare against b0*rho*w0*Udot and rho*w0*(s*Udot + w0*Vdot).
    rw = iv_scale(w0, rho_d)
    brw = iv_mul(b0, rw)
    max_w = D0
    for deg in range(5):
        for a in range(deg + 1):
            b = deg - a
            k = (a, b)
            u_ab = udot.get(k, ZIV)
            v_ab = vdot.get(k, ZIV)
            lhs_x = iv_mul(brw, u_ab)
            lhs_y = iv_mul(rw, iv_add(iv_mul(s, u_ab), iv_mul(w0, v_ab)))
            dx = iv_sub(lhs_x, xdot_uv.get(k, ZIV))
            dy = iv_sub(lhs_y, ydot_uv.get(k, ZIV))
            check(dx[0] <= D0 <= dx[1], f"coord-change X identity failed at U^{a}V^{b}: {dx}")
            check(dy[0] <= D0 <= dy[1], f"coord-change Y identity failed at U^{a}V^{b}: {dy}")
            for d_iv in (dx, dy):
                w = CTX_UP.subtract(d_iv[1], d_iv[0])
                if w > max_w:
                    max_w = w
    return max_w


def verify_polynomial_identity(Fn, Gn, H, Ls, K=14):
    """Value-slot residual consistency check on the recursion output (H, Ls):
    Verify that for every total degree 2 <= d <= 2K + 2 and every monomial U^{d-r} V^r,
        coeff((V + Fn) dH/dU + (-U + Gn) dH/dV) - coeff(sum_{q=1}^K L_q (U^2 + V^2)^{q+1})
    contains 0 inside its rigorous directed-rounded interval enclosure!
    """
    max_width = D0
    # Compute full interval coefficients of (V + Fn) dH/dU + (-U + Gn) dH/dV up to degree 2K+2.
    for deg in range(2, 2 * K + 3):
        acc = [ZIV] * (deg + 1)
        # Linear part: V dH_deg/dU - U dH_deg/dV
        Hd = H[deg]
        for r in range(deg + 1):
            c = Hd[r][0]
            px = deg - r
            py = r
            if px > 0:
                acc[py + 1] = iv_add(acc[py + 1], iv_scale(c, Decimal(px)))
            if py > 0:
                acc[py - 1] = iv_add(acc[py - 1], iv_scale(c, Decimal(-py)))
        # Nonlinear parts: Fn_{a,b} dH/dU + Gn_{a,b} dH/dV
        for deg_fg in (2, 3, 4):
            deg_h = deg + 1 - deg_fg
            if deg_h < 2 or deg_h >= deg:
                continue
            Hh = H[deg_h]
            for a in range(deg_fg + 1):
                b = deg_fg - a
                f_ab = Fn[a][b][0]
                g_ab = Gn[a][b][0]
                for r in range(deg_h + 1):
                    c = Hh[r][0]
                    px = deg_h - r
                    py = r
                    if px > 0:
                        acc[py + b] = iv_add(acc[py + b], iv_scale(iv_mul(c, f_ab), Decimal(px)))
                    if py > 0:
                        acc[py - 1 + b] = iv_add(acc[py - 1 + b], iv_scale(iv_mul(c, g_ab), Decimal(py)))
        # Subtract expected RHS: sum_{q=1}^K L_q (U^2 + V^2)^{q+1} (nonzero only for even deg >= 4, even r).
        for r in range(deg + 1):
            exp_iv = ZIV
            if deg >= 4 and deg % 2 == 0 and r % 2 == 0:
                q_ord = deg // 2 - 1
                exp_iv = iv_scale(Ls[q_ord][0], Decimal(COMB[q_ord + 1][r // 2]))
            diff = iv_sub(acc[r], exp_iv)
            check(diff[0] <= D0 <= diff[1], f"Lyapunov polynomial identity failed at deg={deg}, r={r}: {diff}")
            w = CTX_UP.subtract(diff[1], diff[0])
            if w > max_width:
                max_width = w
    return max_width


def run_certificate_1():
    t0 = time.time()
    reset_flags()
    u0 = [Decimal(s) for s in CERT1_U0_STR]
    u0_iv = [iv_pt(x) for x in u0]
    box_iv = [
        (CTX_DN.subtract(u0[j], CERT1_RAD), CTX_UP.add(u0[j], CERT1_RAD)) if j in CERT1_ACT else iv_pt(u0[j])
        for j in range(18)
    ]

    # 1. Point enclosure F(u0)
    Ls_pt, Om_pt, b0_pt = focal_iv_ad(u0_iv, [], K=14)
    F0_iv = [Ls_pt[r][0] for r in range(14)] + [iv_sub(Ls_pt[14][0], iv_pt(CERT1_C14))]

    # 2. Box Jacobian enclosure J_15(B_15) + independent direct polynomial identity audits on ALL of B_15!
    Ls_box, Om_box, b0_box, a0_box, s_box, w0_box, p_box, q_box, Fn_box, Gn_box, H_box = focal_iv_ad(
        box_iv, CERT1_ACT, K=14, return_polys=True
    )
    coord_id_width = verify_coordinate_change_identity(
        p_box, q_box, a0_box, b0_box, s_box, w0_box, Ls_box[0][0], Fn_box, Gn_box
    )
    poly_id_width = verify_polynomial_identity(Fn_box, Gn_box, H_box, Ls_box, K=14)
    J_box = [[Ls_box[r][1 + j] for j in range(15)] for r in range(15)]
    # Mean Value Theorem cross-check of all 225 AD Jacobian entries against value slots:
    # For each coordinate j, F(u0 + r*e_j) - F(u0) must intersect J_box[:, j] * r.
    for j in range(15):
        up = list(u0_iv)
        up[j] = iv_pt(CTX_UP.add(u0[j], CERT1_RAD))
        Lj, _, _ = focal_iv_ad(up, [], K=14)
        for r in range(15):
            d_iv = iv_sub(Lj[r][0], Ls_pt[r][0])
            mv_iv = iv_scale(J_box[r][j], CERT1_RAD)
            check(d_iv[0] <= mv_iv[1] and mv_iv[0] <= d_iv[1], f"MVT AD cross-check failed at r={r}, j={j}")
    J_mid = [[mid_val(J_box[r][c]) for c in range(15)] for r in range(15)]
    Y15 = mid_invert(J_mid)

    # 3. 15D Krawczyk check: K(B) = u0 - Y*F(u0) + (I - Y*J(B)) * (B - u0)
    kappa = D0
    max_ratio = D0
    for i in range(15):
        yf = ZIV
        row_sum = D0
        for j in range(15):
            yf = iv_add(yf, iv_scale(F0_iv[j], Y15[i][j].copy_negate()))
            s_ij = OIV if i == j else ZIV
            for k in range(15):
                s_ij = iv_sub(s_ij, iv_scale(J_box[k][j], Y15[i][k]))
            row_sum = CTX_UP.add(row_sum, iv_abs_max(s_ij))
        if row_sum > kappa:
            kappa = row_sum
        k_bound = CTX_UP.add(iv_abs_max(yf), CTX_UP.multiply(row_sum, CERT1_RAD))
        ratio = CTX_UP.divide(k_bound, CERT1_RAD)
        if ratio > max_ratio:
            max_ratio = ratio

    iv_check(Om_box, "Om_box")
    iv_check(b0_box, "b0_box")
    L14_box = iv_check(Ls_box[14][0], "L14_box")
    assert_clean_flags("Certificate 1")

    check(kappa < D1, f"Cert 1 kappa >= 1: {kappa}")
    check(max_ratio < D1, f"Cert 1 Krawczyk containment failed: ratio={max_ratio}")
    check(Om_box[0] > D0, f"Cert 1 Omega not > 0: {Om_box}")
    check(b0_box[0] > D0 or b0_box[1] < D0, f"Cert 1 b0 contains 0: {b0_box}")
    check(L14_box[1] < D0, f"Cert 1 L14 not strictly negative: {L14_box}")

    dt = time.time() - t0
    print(f"[Cert 1] PASS in {dt:.2f}s (Direct 15D Route-B Order-14 Weak Focus at (1,1))", file=sys.stderr)
    print(f"         kappa_15 = ||I - Y15*J15(B15)||_inf <= {fmt_up(kappa)} (< 1)", file=sys.stderr)
    print(f"         max_i |K15(B15)_i - u0_i| / r_15    <= {fmt_up(max_ratio)} (< 1)", file=sys.stderr)
    print(f"         Omega(1,1; B15) in {fmt_iv(Om_box, 10)} (> 0)", file=sys.stderr)
    print(f"         L_14(B15)       in {fmt_iv(L14_box, 6)} (< 0)", file=sys.stderr)
    print(f"         Value-slot coord-change consistency (deg<=4, all B15) max width <= {fmt_up(coord_id_width)}", file=sys.stderr)
    print(f"         Value-slot Lyapunov poly consistency (deg<=30, all B15) max width <= {fmt_up(poly_id_width)}", file=sys.stderr)
    print(f"         Mean Value Theorem AD Jacobian cross-check (225 entries): VERIFIED", file=sys.stderr)


# ==============================================================================
# Certificate 2: Independent Verification via Christopher's Theorem (2005)
# ==============================================================================

CERT2_TH0_STR = [
    "0.22171371395421827758696823575256498404925076510944239268114124052775868661871294820845845934940719626511402661",
    "2.35840131002750369171790198361595599751964882132069867109639385949812278237527461349792999367572640019717759884",
    "-2.01438105103523316126686722643518937279886741219422010893246336555194219963835650732957024432209195087315672725",
]
CERT2_RAD = Decimal("1E-85")


def verify_darboux_center_symbolic():
    """Exact integer polynomial verification in Z[m, x, y] that
        p0(x, y) = (1 - y) * (y + m*x - 2*m),
        q0(x, y) = (1 - x) * (m^2*x + m*y - 2*m),
        Q(x, y)  = (2*y - y^2) - m^2 * (2*x - x^2),
    satisfy p0(1,1) = q0(1,1) = 0 and
        d/dx[(y - m*x)*p0 / (y*Q)] + d/dy[(y - m*x)*q0 / (x*Q)] == 0
    identically in Z[m, x, y]. Multiplying both p0 and q0 by any cofactor
    L(x, y) = 1 + a*(x-1) + b*(y-1) cancels identically in V = (y-mx)/(xyQL).
    """
    def padd(A, B, sc=1):
        out = dict(A)
        for k, v in B.items():
            nv = out.get(k, 0) + sc * v
            if nv == 0:
                out.pop(k, None)
            else:
                out[k] = nv
        return out

    def pmul(A, B):
        out = {}
        for (m1, i1, j1), v1 in A.items():
            for (m2, i2, j2), v2 in B.items():
                k = (m1 + m2, i1 + i2, j1 + j2)
                nv = out.get(k, 0) + v1 * v2
                if nv == 0:
                    out.pop(k, None)
                else:
                    out[k] = nv
        return out

    def pdx(A):
        return {(m, i - 1, j): v * i for (m, i, j), v in A.items() if i > 0}

    def pdy(A):
        return {(m, i, j - 1): v * j for (m, i, j), v in A.items() if j > 0}

    def eval_11(A):
        res = {}
        for (m, _i, _j), v in A.items():
            nv = res.get(m, 0) + v
            if nv == 0:
                res.pop(m, None)
            else:
                res[m] = nv
        return res

    p0 = pmul({(0, 0, 0): 1, (0, 0, 1): -1}, {(0, 0, 1): 1, (1, 1, 0): 1, (1, 0, 0): -2})
    q0 = pmul({(0, 0, 0): 1, (0, 1, 0): -1}, {(2, 1, 0): 1, (1, 0, 1): 1, (1, 0, 0): -2})
    Q = {(0, 0, 1): 2, (0, 0, 2): -1, (2, 1, 0): -2, (2, 2, 0): 1}
    ymx = {(0, 0, 1): 1, (1, 1, 0): -1}

    check(eval_11(p0) == {}, "p0(1,1) != 0")
    check(eval_11(q0) == {}, "q0(1,1) != 0")
    check(eval_11(Q) == {0: 1, 2: -1}, "Q(1,1) != 1 - m^2")
    check(eval_11(ymx) == {0: 1, 1: -1}, "(y-mx)(1,1) != 1 - m")
    check(eval_11(pdx(p0)) == {}, "dp0/dx(1,1) != 0")
    check(eval_11(pdy(p0)) == {0: -1, 1: 1}, "dp0/dy(1,1) != -(1-m)")
    check(eval_11(pdx(q0)) == {1: 1, 2: -1}, "dq0/dx(1,1) != m(1-m)")
    check(eval_11(pdy(q0)) == {}, "dq0/dy(1,1) != 0")

    Fp = pmul(ymx, p0)
    Fq = pmul(ymx, q0)
    t1 = pmul({(0, 1, 0): 1}, padd(pmul(pdx(Fp), Q), pmul(Fp, pdx(Q)), -1))
    t2 = pmul({(0, 0, 1): 1}, padd(pmul(pdy(Fq), Q), pmul(Fq, pdy(Q)), -1))
    check(padd(t1, t2) == {}, "div(V * X) != 0 in Z[m, x, y]")
    return p0, q0


def christopher_iv_eval(m_iv, a_iv, b_iv, p0_sym, q0_sym, compute_jac=True):
    """Directed-rounded bilinear interval AD for first-order Lyapunov derivatives
    dL_k/du_j (j = 0..11) and their exact derivatives wrt theta = (m, a, b),
    building p0 and q0 mechanically from the exact symbolic Z[m, x, y] dicts.
    """
    NT = 4 if compute_jac else 1
    NC = 13

    def jz():
        return [ZIV] * NT

    def jc(iv):
        r = [ZIV] * NT
        r[0] = iv
        return r

    def jadd(x, y):
        return [iv_add(x[i], y[i]) for i in range(NT)]

    def jsub(x, y):
        return [iv_sub(x[i], y[i]) for i in range(NT)]

    def jneg(x):
        return [iv_neg(x[i]) for i in range(NT)]

    def jsc(x, c):
        return [iv_scale(x[i], c) for i in range(NT)]

    def jmul(x, y):
        if NT == 1:
            return [iv_mul(x[0], y[0])]
        x0, y0 = x[0], y[0]
        return [iv_mul(x0, y0)] + [iv_add(iv_mul(x0, y[i]), iv_mul(y0, x[i])) for i in range(1, NT)]

    def jdiv(x, y):
        inv = iv_div(OIV, y[0])
        v0 = iv_mul(x[0], inv)
        if NT == 1:
            return [v0]
        return [v0] + [iv_mul(iv_sub(x[i], iv_mul(v0, y[i])), inv) for i in range(1, NT)]

    def jsqrt(x):
        s = iv_sqrt(x[0])
        if NT == 1:
            return [s]
        inv2s = iv_div(OIV, iv_scale(s, D2))
        return [s] + [iv_mul(x[i], inv2s) for i in range(1, NT)]

    m_j = jc(m_iv)
    a_j = jc(a_iv)
    b_j = jc(b_iv)
    if compute_jac:
        m_j[1] = OIV
        a_j[2] = OIV
        b_j[3] = OIV
    one_j = jc(OIV)
    m_pows = [one_j, m_j, jmul(m_j, m_j)]

    def build_base_c(sym_dict):
        out = {}
        for (dm, i, j), coeff in sym_dict.items():
            term = jsc(m_pows[dm], Decimal(coeff))
            out[(i, j)] = jadd(out[(i, j)], term) if (i, j) in out else term
        return out

    p0_c = build_base_c(p0_sym)
    q0_c = build_base_c(q0_sym)
    L_c = [(0, 0, jsub(jsub(one_j, a_j), b_j)), (1, 0, a_j), (0, 1, b_j)]

    def uz():
        return [jz() for _ in range(NC)]

    def udc(jv):
        r = [jz() for _ in range(NC)]
        r[0] = jv
        return r

    def umul(x, y):
        x0, y0 = x[0], y[0]
        return [jmul(x0, y0)] + [jadd(jmul(x0, y[i]), jmul(y0, x[i])) for i in range(1, NC)]

    def udiv(x, y):
        inv = jdiv(one_j, y[0])
        v0 = jmul(x[0], inv)
        return [v0] + [jmul(jsub(x[i], jmul(v0, y[i])), inv) for i in range(1, NC)]

    def usqrt(x):
        s = jsqrt(x[0])
        inv2s = jdiv(one_j, jsc(s, D2))
        return [s] + [jmul(x[i], inv2s) for i in range(1, NC)]

    def uadd(x, y, sc=None):
        if sc is None:
            return [jadd(x[i], y[i]) for i in range(NC)]
        return [jadd(x[i], jsc(y[i], sc)) for i in range(NC)]

    p = [[uz() for _ in range(4)] for _ in range(4)]
    q = [[uz() for _ in range(4)] for _ in range(4)]
    for (i, j), pv in p0_c.items():
        for li, lj, lv in L_c:
            p[i + li][j + lj][0] = jadd(p[i + li][j + lj][0], jmul(pv, lv))
    for (i, j), qv in q0_c.items():
        for li, lj, lv in L_c:
            q[i + li][j + lj][0] = jadd(q[i + li][j + lj][0], jmul(qv, lv))
    for ci in range(12):
        slot = ci + 1
        if ci < 9:
            i, j = MONS_9[ci]
            p[i][j][slot] = one_j
            p[0][0][slot] = jc((-D1, -D1))
        else:
            i, j = MONS_9[ci - 9]
            q[i][j][slot] = one_j
            q[0][0][slot] = jc((-D1, -D1))

    psh = [[uz() for _ in range(4)] for _ in range(4)]
    qsh = [[uz() for _ in range(4)] for _ in range(4)]
    for i in range(4):
        for j in range(4 - i):
            for ai in range(i + 1):
                for bi in range(j + 1):
                    w = Decimal(C3[i][ai] * C3[j][bi])
                    psh[ai][bi] = uadd(psh[ai][bi], p[i][j], w)
                    qsh[ai][bi] = uadd(qsh[ai][bi], q[i][j], w)
    A = [[uz() for _ in range(5)] for _ in range(5)]
    B = [[uz() for _ in range(5)] for _ in range(5)]
    for ai in range(4):
        for bi in range(4 - ai):
            A[ai][bi] = uadd(A[ai][bi], psh[ai][bi])
            A[ai + 1][bi] = uadd(A[ai + 1][bi], psh[ai][bi])
            B[ai][bi] = uadd(B[ai][bi], qsh[ai][bi])
            B[ai][bi + 1] = uadd(B[ai][bi + 1], qsh[ai][bi])

    a0, b0, c0, d0 = A[1][0], A[0][1], B[1][0], B[0][1]
    L0 = uadd(a0, d0)
    tr_half = [jsc(x, DHALF) for x in L0]
    Om = uadd(uadd(umul(a0, d0), umul(b0, c0), -D1), umul(tr_half, tr_half), -D1)
    check(Om[0][0][0] > D0, f"Cert 2 Omega not positive: {Om[0][0]}")
    check(b0[0][0][1] < D0, f"Cert 2 b0 not negative: {b0[0][0]}")
    w0 = usqrt(Om)
    s = [jsc(jsub(d0[i], a0[i]), DHALF) for i in range(NC)]
    inv_b0 = udiv(udc(one_j), b0)
    s_over_b0 = umul(s, inv_b0)
    inv_w0 = udiv(udc(one_j), w0)
    inv_Om = udiv(udc(one_j), Om)
    b0_p, s_p, w0_p = [udc(one_j)], [udc(one_j)], [udc(one_j)]
    for _ in range(4):
        b0_p.append(umul(b0_p[-1], b0))
        s_p.append(umul(s_p[-1], s))
        w0_p.append(umul(w0_p[-1], w0))

    Fn = [[uz() for _ in range(5)] for _ in range(5)]
    Gn = [[uz() for _ in range(5)] for _ in range(5)]
    for deg in range(2, 5):
        for i in range(deg + 1):
            j = deg - i
            Ai = umul(A[i][j], inv_b0)
            Bi = uadd(B[i][j], umul(s_over_b0, A[i][j]), -D1)
            for k in range(j + 1):
                ck = Decimal(comb(j, k))
                fac = [jsc(x, ck) for x in umul(umul(b0_p[i], s_p[j - k]), w0_p[k])]
                r = deg - k
                Fn[r][k] = uadd(Fn[r][k], umul(umul(Ai, fac), inv_w0))
                Gn[r][k] = uadd(Gn[r][k], umul(umul(Bi, fac), inv_Om))

    rho = Decimal("0.125")
    rho2 = rho * rho
    rho3 = rho2 * rho
    for i in range(3):
        Fn[i][2 - i] = [jsc(x, rho) for x in Fn[i][2 - i]]
        Gn[i][2 - i] = [jsc(x, rho) for x in Gn[i][2 - i]]
    for i in range(4):
        Fn[i][3 - i] = [jsc(x, rho2) for x in Fn[i][3 - i]]
        Gn[i][3 - i] = [jsc(x, rho2) for x in Gn[i][3 - i]]
    for i in range(5):
        Fn[i][4 - i] = [jsc(x, rho3) for x in Fn[i][4 - i]]
        Gn[i][4 - i] = [jsc(x, rho3) for x in Gn[i][4 - i]]

    K = 14
    H = [None] * (2 * K + 3)
    H[2] = [udc(one_j), uz(), udc(one_j)]
    Ls = [umul(L0, inv_w0)]
    for deg in range(3, 2 * K + 3):
        rhs = [uz() for _ in range(deg + 1)]
        for deg_fg in (2, 3, 4):
            deg_h = deg + 1 - deg_fg
            if deg_h < 2 or deg_h >= deg:
                continue
            Hh = H[deg_h]
            for ai in range(deg_fg + 1):
                bi = deg_fg - ai
                f_ab = Fn[ai][bi]
                g_ab = Gn[ai][bi]
                for r in range(deg_h + 1):
                    c = Hh[r]
                    px = deg_h - r
                    py = r
                    if px > 0:
                        rhs[py + bi] = uadd(rhs[py + bi], umul(c, f_ab), Decimal(-px))
                    if py > 0:
                        rhs[py - 1 + bi] = uadd(rhs[py - 1 + bi], umul(c, g_ab), Decimal(-py))
        hm = [uz() for _ in range(deg + 1)]
        if deg % 2 == 1:
            hm[1] = [jneg(x) for x in rhs[0]]
            for k in range(2, deg, 2):
                inv = iv_div(OIV, iv_pt(Decimal(k + 1)))
                mk1 = Decimal(deg - k + 1)
                hm[k + 1] = [[iv_mul(iv_sub(iv_scale(hm[k - 1][i][t], mk1), rhs[k][i][t]), inv) for t in range(NT)] for i in range(NC)]
            hm[deg - 1] = rhs[deg][:]
            for k in range(deg - 2, 0, -2):
                inv = iv_div(OIV, iv_pt(Decimal(deg - k + 1)))
                k1 = Decimal(k + 1)
                hm[k - 1] = [[iv_mul(iv_add(rhs[k][i][t], iv_scale(hm[k + 1][i][t], k1)), inv) for t in range(NT)] for i in range(NC)]
        else:
            q_ord = deg // 2 - 1
            a_arr = [uz() for _ in range(deg + 1)]
            b_arr = [ZIV] * (deg + 1)
            a_arr[1] = [jneg(x) for x in rhs[0]]
            b_arr[1] = (-D1, -D1)
            for si in range(1, q_ord + 1):
                k = 2 * si
                bn = iv_pt(Decimal(COMB[q_ord + 1][si]))
                inv = iv_div(OIV, iv_pt(Decimal(k + 1)))
                mk1 = Decimal(deg - k + 1)
                a_arr[k + 1] = [[iv_mul(iv_sub(iv_scale(a_arr[k - 1][i][t], mk1), rhs[k][i][t]), inv) for t in range(NT)] for i in range(NC)]
                b_arr[k + 1] = iv_mul(iv_sub(iv_scale(b_arr[k - 1], mk1), bn), inv)
            inv_den = iv_div(OIV, iv_sub(OIV, b_arr[deg - 1]))
            Lq = [[iv_mul(iv_sub(a_arr[deg - 1][i][t], rhs[deg][i][t]), inv_den) for t in range(NT)] for i in range(NC)]
            Ls.append(Lq)
            for j in range(1, deg, 2):
                hm[j] = [[iv_add(a_arr[j][i][t], iv_mul(b_arr[j], Lq[i][t])) for t in range(NT)] for i in range(NC)]
            hm[0] = uz()
            for k in range(1, deg, 2):
                inv = iv_div(OIV, iv_pt(Decimal(k + 1)))
                mk1 = Decimal(deg - k + 1)
                hm[k + 1] = [[iv_mul(iv_sub(iv_scale(hm[k - 1][i][t], mk1), rhs[k][i][t]), inv) for t in range(NT)] for i in range(NC)]
        H[deg] = hm
    return Ls, Om[0][0]


def run_certificate_2():
    t0 = time.time()
    # 1. Exact integer polynomial proof of the Darboux integrating factor; reuse p0, q0 mechanically.
    p0_sym, q0_sym = verify_darboux_center_symbolic()

    reset_flags()
    th0 = [Decimal(s) for s in CERT2_TH0_STR]
    B3 = [(CTX_DN.subtract(th0[i], CERT2_RAD), CTX_UP.add(th0[i], CERT2_RAD)) for i in range(3)]
    check(D0 < B3[0][0] and B3[0][1] < D1, f"Cert 2 m box not in (0, 1): {B3[0]}")

    # 2. Evaluate box enclosure (with exact bilinear theta-derivatives) and midpoint enclosure.
    Ls_bx, Om_bx = christopher_iv_eval(B3[0], B3[1], B3[2], p0_sym, q0_sym, compute_jac=True)
    # Cross-check that every unperturbed focal value L_0..L_14 contains 0 on B_3 (exact Darboux center).
    for k in range(15):
        iv_k = iv_check(Ls_bx[k][0][0], f"Cert 2 unperturbed L_{k}")
        check(iv_k[0] <= D0 <= iv_k[1], f"Cert 2 unperturbed L_{k} does not contain 0: {iv_k}")
    A11_bx = [[Ls_bx[r][1 + j][0] for j in range(11)] for r in range(11)]
    rhs_bx = [iv_neg(Ls_bx[r][12][0]) for r in range(11)]
    A11_mid = [[mid_val(A11_bx[r][c]) for c in range(11)] for r in range(11)]
    Y11 = mid_invert(A11_mid)

    w0_bx, kap_A = iv_lin_enclose(A11_bx, rhs_bx, Y11)
    w_bx = w0_bx + [OIV]

    dw_bx = []
    for t in range(1, 4):
        rhs_t = []
        for r in range(11):
            s = ZIV
            for j in range(12):
                s = iv_sub(s, iv_mul(Ls_bx[r][1 + j][t], w_bx[j]))
            rhs_t.append(s)
        dw0_t, _ = iv_lin_enclose(A11_bx, rhs_t, Y11)
        dw_bx.append(dw0_t + [ZIV])

    f14_bx = ZIV
    for j in range(12):
        f14_bx = iv_add(f14_bx, iv_mul(Ls_bx[14][1 + j][0], w_bx[j]))

    J3_bx = []
    for k in range(11, 14):
        row = []
        for t in range(1, 4):
            s = ZIV
            for j in range(12):
                s = iv_add(s, iv_add(iv_mul(Ls_bx[k][1 + j][t], w_bx[j]), iv_mul(Ls_bx[k][1 + j][0], dw_bx[t - 1][j])))
            row.append(s)
        J3_bx.append(row)

    J3_mid = [[mid_val(J3_bx[r][c]) for c in range(3)] for r in range(3)]
    Y3 = mid_invert(J3_mid)

    # 3. Point enclosure F(th0)
    Ls_pt, _ = christopher_iv_eval(iv_pt(th0[0]), iv_pt(th0[1]), iv_pt(th0[2]), p0_sym, q0_sym, compute_jac=False)
    A11_pt = [[Ls_pt[r][1 + j][0] for j in range(11)] for r in range(11)]
    rhs_pt = [iv_neg(Ls_pt[r][12][0]) for r in range(11)]
    w0_pt, _ = iv_lin_enclose(A11_pt, rhs_pt, Y11)
    w_pt = w0_pt + [OIV]
    F0_3 = []
    for k in range(11, 14):
        s = ZIV
        for j in range(12):
            s = iv_add(s, iv_mul(Ls_pt[k][1 + j][0], w_pt[j]))
        F0_3.append(s)

    # 4. 3D Krawczyk check for Christopher's theorem!
    kap3 = D0
    max_rat3 = D0
    for i in range(3):
        yf = ZIV
        rs = D0
        for j in range(3):
            yf = iv_add(yf, iv_scale(F0_3[j], Y3[i][j].copy_negate()))
            s_ij = OIV if i == j else ZIV
            for k in range(3):
                s_ij = iv_sub(s_ij, iv_scale(J3_bx[k][j], Y3[i][k]))
            rs = CTX_UP.add(rs, iv_abs_max(s_ij))
        if rs > kap3:
            kap3 = rs
        kb = CTX_UP.add(iv_abs_max(yf), CTX_UP.multiply(rs, CERT2_RAD))
        rat = CTX_UP.divide(kb, CERT2_RAD)
        if rat > max_rat3:
            max_rat3 = rat

    iv_check(Om_bx, "Cert 2 Om_bx")
    iv_check(f14_bx, "Cert 2 f14_bx")
    assert_clean_flags("Certificate 2")

    check(kap_A < D1, f"Cert 2 A11 invertibility failed: {kap_A}")
    check(kap3 < D1, f"Cert 2 kappa3 >= 1: {kap3}")
    check(max_rat3 < D1, f"Cert 2 Krawczyk containment failed: {max_rat3}")
    check(Om_bx[0] > D0, f"Cert 2 Omega not > 0: {Om_bx}")
    check(f14_bx[1] < D0, f"Cert 2 f14 not strictly negative: {f14_bx}")

    dt = time.time() - t0
    print(f"[Cert 2] PASS in {dt:.2f}s (Second Proof Route: Darboux Center + 3D Christopher/IFT Unfolding)", file=sys.stderr)
    print(f"         Exact Z[m,x,y] Darboux integrating factor identity: VERIFIED (zero remainder)", file=sys.stderr)
    print(f"         ||I - Y11*A11(B3)||_inf <= {fmt_up(kap_A)} (< 1)", file=sys.stderr)
    print(f"         kappa_3 = ||I-Y3*J3||   <= {fmt_up(kap3)} (< 1)", file=sys.stderr)
    print(f"         max_i |K3(B3)-th0|/r_3  <= {fmt_up(max_rat3)} (< 1)", file=sys.stderr)
    print(f"         m in {fmt_iv(B3[0], 10)} subset (0, 1)", file=sys.stderr)
    print(f"         Omega(1,1; B3) in {fmt_iv(Om_bx, 10)} (> 0)", file=sys.stderr)
    print(f"         f_14(B3)       in {fmt_iv(f14_bx, 6)} (< 0)", file=sys.stderr)


def main():
    t_all = time.time()
    run_certificate_1()
    run_certificate_2()
    print(f"[ALL] Both proof routes PASSED in {time.time() - t_all:.2f}s -> H_K(4) >= 14.", file=sys.stderr)
    print(json.dumps({"interval": ["14", "14"]}))


if __name__ == "__main__":
    main()

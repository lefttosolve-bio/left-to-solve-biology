"""Certified proof of 9 nondegenerate positive steady states for n = 5 phosphorylation network.

Exhibits 30 explicit positive rational mass-action rate constants and 3 positive rational
conservation totals for the 5-site sequential distributive phosphorylation/dephosphorylation
network (18 species, 30 reactions, 3 conservation laws), attaining the theoretical Wang-Sontag
maximum 2n - 1 = 9 nondegenerate positive steady states in a single compatibility class.

Rigorous zero-float verification pipeline:
  1. Rebuilds all 18 mass-action ODEs and 3 conservation laws directly from the 30 rational
     rate constants (a_i, b_i, c_i, alpha_i, beta_i, gamma_i) and totals (E_tot, F_tot, S_tot).
  2. Derives the exact rational parametrization x(u) (u = E/F) and univariate polynomial
     N(u) in Z[u] directly from the 30 rates, and verifies SYMBOLICALLY in exact Q[u] that
     all 18 ODEs and the E_tot, F_tot conservation laws vanish identically, while the S_tot
     conservation residual equals N_raw(u) / (u * D(u) * G(u)) identically.
  3. Proves N(u) is squarefree (gcd(N, N') = 1) and applies an exact primitive Sturm sequence
     to certify that N(u) has exactly 9 distinct real roots in (0, 1), isolating each root
     into a pairwise disjoint exact rational bracket [l_m, r_m] of width < 1e-35.
  4. Using 80-digit directed-rounding Decimal interval arithmetic (ROUND_FLOOR / ROUND_CEILING,
     zero IEEE-754 floats), certifies for every root m = 1..9:
       (a) All 18 species concentrations lie strictly above 0 (lo > 0);
       (b) All 18 mass-action ODE residuals and all 3 conservation residuals contain 0;
       (c) The 18x18 augmented Jacobian M_aug (replacing the E, F, S_0 rows of the full
           mass-action Jacobian by the 3 conservation gradients, whose nonsingularity is
           algebraically equivalent to nonsingularity of the 15x15 Jacobian restricted to
           the compatibility class) is strictly nonsingular across the entire root box via
           interval Gaussian elimination with certified nonzero pivots.

Prints progress to stderr and ONE final JSON line to stdout: {"interval": ["9", "9"]}.
"""
import decimal
import json
import sys
import time
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR
from fractions import Fraction
from math import gcd

N_SITES = 5
PREC = 80


# --- Exact directed-rounding Decimal interval arithmetic (zero IEEE-754 floats) -------------

CTX_FLOOR = decimal.Context(prec=PREC, rounding=ROUND_FLOOR)
CTX_CEIL = decimal.Context(prec=PREC, rounding=ROUND_CEILING)


class IV:
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None):
        if isinstance(lo, Fraction):
            a = CTX_FLOOR.divide(Decimal(lo.numerator), Decimal(lo.denominator))
            b = CTX_CEIL.divide(Decimal(lo.numerator), Decimal(lo.denominator))
            if hi is not None:
                assert isinstance(hi, Fraction) and lo <= hi
                b = CTX_CEIL.divide(Decimal(hi.numerator), Decimal(hi.denominator))
            self.lo, self.hi = a, b
        elif isinstance(lo, int):
            d = Decimal(lo)
            self.lo = d
            self.hi = d if hi is None else Decimal(hi)
        else:
            self.lo = lo
            self.hi = lo if hi is None else hi
        assert self.lo <= self.hi

    def __add__(self, other):
        if not isinstance(other, IV):
            other = IV(other)
        return IV(CTX_FLOOR.add(self.lo, other.lo), CTX_CEIL.add(self.hi, other.hi))

    def __sub__(self, other):
        if not isinstance(other, IV):
            other = IV(other)
        return IV(CTX_FLOOR.subtract(self.lo, other.hi), CTX_CEIL.subtract(self.hi, other.lo))

    def __neg__(self):
        return IV(self.hi.copy_negate(), self.lo.copy_negate())

    def __mul__(self, other):
        if not isinstance(other, IV):
            other = IV(other)
        a, b, c, d = self.lo, self.hi, other.lo, other.hi
        lo = min(
            CTX_FLOOR.multiply(a, c),
            CTX_FLOOR.multiply(a, d),
            CTX_FLOOR.multiply(b, c),
            CTX_FLOOR.multiply(b, d),
        )
        hi = max(
            CTX_CEIL.multiply(a, c),
            CTX_CEIL.multiply(a, d),
            CTX_CEIL.multiply(b, c),
            CTX_CEIL.multiply(b, d),
        )
        return IV(lo, hi)

    def __truediv__(self, other):
        if not isinstance(other, IV):
            other = IV(other)
        assert other.lo > 0 or other.hi < 0, "Interval division by zero"
        inv_lo = CTX_FLOOR.divide(Decimal(1), other.hi)
        inv_hi = CTX_CEIL.divide(Decimal(1), other.lo)
        return self * IV(inv_lo, inv_hi)

    def contains_zero(self):
        return self.lo <= 0 <= self.hi

    def is_nonzero(self):
        return self.lo > 0 or self.hi < 0

    def abs_lo(self):
        if self.lo > 0:
            return self.lo
        if self.hi < 0:
            return self.hi.copy_negate()
        return Decimal(0)


# --- Exact polynomial arithmetic over Q and Z -----------------------------------------------

def poly_trim_q(p):
    p = list(p)
    while p and p[-1] == 0:
        p.pop()
    return p


def poly_add_q(a, b):
    L = max(len(a), len(b))
    res = [Fraction(0)] * L
    for i, v in enumerate(a):
        res[i] += v
    for i, v in enumerate(b):
        res[i] += v
    return poly_trim_q(res)


def poly_sub_q(a, b):
    L = max(len(a), len(b))
    res = [Fraction(0)] * L
    for i, v in enumerate(a):
        res[i] += v
    for i, v in enumerate(b):
        res[i] -= v
    return poly_trim_q(res)


def poly_mul_q(a, b):
    if not a or not b:
        return []
    res = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                if bj:
                    res[i + j] += ai * bj
    return poly_trim_q(res)


def poly_scale_q(a, c):
    if c == 0:
        return []
    return poly_trim_q([v * c for v in a])


def poly_q_to_primitive_z(p):
    p = poly_trim_q(p)
    if not p:
        return []
    lcm_d = 1
    for c in p:
        lcm_d = (lcm_d * c.denominator) // gcd(lcm_d, c.denominator)
    z = [c.numerator * (lcm_d // c.denominator) for c in p]
    g = 0
    for c in z:
        g = gcd(g, abs(c))
    if g > 1:
        z = [c // g for c in z]
    if z[-1] < 0:
        z = [-c for c in z]
    return z


def poly_trim_z(p):
    p = list(p)
    while p and p[-1] == 0:
        p.pop()
    return p


def poly_content_z(p):
    g = 0
    for c in p:
        g = gcd(g, abs(c))
        if g == 1:
            return 1
    return g


def poly_primitive_z(p):
    p = poly_trim_z(p)
    if not p:
        return []
    g = poly_content_z(p)
    return [c // g for c in p] if g > 1 else p


def poly_deriv_z(p):
    return poly_trim_z([i * p[i] for i in range(1, len(p))]) if len(p) > 1 else []


def poly_pseudo_rem_z(a, b):
    r = poly_trim_z(a)
    b = poly_trim_z(b)
    db, lb = len(b) - 1, b[-1]
    while len(r) - 1 >= db and r:
        sh = len(r) - 1 - db
        lr = r[-1]
        g = gcd(abs(lr), abs(lb))
        mul_r = abs(lb) // g
        mul_b = (lr // g) * (1 if lb > 0 else -1)
        for i in range(len(r)):
            r[i] *= mul_r
        for i in range(db + 1):
            r[i + sh] -= mul_b * b[i]
        r = poly_trim_z(r)
    return r


def poly_gcd_z(a, b):
    a = poly_primitive_z(a)
    if a and a[-1] < 0:
        a = [-c for c in a]
    b = poly_primitive_z(b)
    if b and b[-1] < 0:
        b = [-c for c in b]
    while b:
        r = poly_pseudo_rem_z(a, b)
        r = poly_primitive_z(r)
        if r and r[-1] < 0:
            r = [-c for c in r]
        a, b = b, r
    return a


def eval_poly_z_at_frac(p, x):
    """Exact sign/value of integer polynomial p at Fraction x via homogeneous integer Horner."""
    num, den = x.numerator, x.denominator
    # Compute den^d * p(num/den) exactly in Python integers
    d = len(p) - 1
    acc = p[d]
    den_pow = 1
    for k in range(d - 1, -1, -1):
        den_pow *= den
        acc = acc * num + p[k] * den_pow
    return acc  # same sign as p(x) since den > 0


def build_sturm_chain(p):
    """Exact primitive Sturm chain for squarefree integer polynomial p."""
    g = poly_gcd_z(p, poly_deriv_z(p))
    assert len(g) == 1, f"Polynomial is not squarefree: gcd degree {len(g) - 1}"
    chain = [p, poly_primitive_z(poly_deriv_z(p))]
    while len(chain[-1]) > 1:
        rem = poly_pseudo_rem_z(chain[-2], chain[-1])
        assert rem, "Unexpected zero remainder in squarefree Sturm chain"
        neg_rem = [-c for c in rem]
        c = poly_content_z(neg_rem)
        chain.append([v // c for v in neg_rem] if c > 1 else neg_rem)
    assert len(chain[-1]) == 1 and chain[-1][0] != 0
    return chain


def sturm_variations(chain, x):
    """Number of sign changes of Sturm chain at Fraction x."""
    signs = []
    for poly in chain:
        v = eval_poly_z_at_frac(poly, x)
        if v > 0:
            signs.append(1)
        elif v < 0:
            signs.append(-1)
    return sum(1 for i in range(len(signs) - 1) if signs[i] != signs[i + 1])


def isolate_roots_sturm(chain, lo, hi):
    """Isolate all real roots in (lo, hi) using exact Sturm bisection."""
    v_lo = sturm_variations(chain, lo)
    v_hi = sturm_variations(chain, hi)
    count = v_lo - v_hi
    if count == 0:
        return []
    if count == 1:
        # Ensure endpoints are not roots
        assert eval_poly_z_at_frac(chain[0], lo) != 0
        assert eval_poly_z_at_frac(chain[0], hi) != 0
        return [(lo, hi)]
    mid = (lo + hi) / 2
    assert eval_poly_z_at_frac(chain[0], mid) != 0
    return isolate_roots_sturm(chain, lo, mid) + isolate_roots_sturm(chain, mid, hi)


def refine_bracket(poly_z, lo, hi, target_width):
    """Exact integer bisection refining sign-change bracket [lo, hi] to width < target_width."""
    s_lo = 1 if eval_poly_z_at_frac(poly_z, lo) > 0 else -1
    s_hi = 1 if eval_poly_z_at_frac(poly_z, hi) > 0 else -1
    assert s_lo * s_hi < 0
    while hi - lo > target_width:
        mid = (lo + hi) / 2
        val = eval_poly_z_at_frac(poly_z, mid)
        if val == 0:
            return mid, mid
        s_mid = 1 if val > 0 else -1
        if s_lo * s_mid < 0:
            hi, s_hi = mid, s_mid
        else:
            lo, s_lo = mid, s_mid
    return lo, hi


# --- Explicit 5-site phosphorylation parameters (30 positive rational rates + 3 totals) -----

def get_parameters():
    """Return exact positive rational mass-action rates (a, b, c, alpha, beta, gamma) and totals.

    Reactions for i = 0, 1, 2, 3, 4:
      S_i + E  <-- b_i / a_i -->  ES_i  -- c_i -->  S_{i+1} + E
      S_{i+1} + F  <-- beta_i / alpha_i -->  FS_{i+1}  -- gamma_i -->  S_i + F
    """
    lam_target = [
        Fraction(1),
        Fraction(1345000),
        Fraction(784800000),
        Fraction(57640000000000),
        Fraction(2812000000000000),
        Fraction(73070000000000000),
    ]
    p_target = [
        Fraction(1483000),
        Fraction(32640000000),
        Fraction(73320000000000),
        Fraction(16800000000000000),
        Fraction(392500000000000000),
    ]
    q_target = [
        Fraction(266900),
        Fraction(26740000000),
        Fraction(20110000000000),
        Fraction(11870000000000000),
        Fraction(313300000000000000),
    ]

    a, b, c = [], [], []
    alpha, beta, gamma = [], [], []
    for i in range(N_SITES):
        ci = q_target[i]
        bi = q_target[i]
        ai = Fraction(2) * p_target[i] * q_target[i] / lam_target[i]
        gi = p_target[i]
        bei = p_target[i]
        ali = Fraction(2) * p_target[i] * q_target[i] / lam_target[i + 1]
        a.append(ai); b.append(bi); c.append(ci)
        alpha.append(ali); beta.append(bei); gamma.append(gi)

    E_tot = Fraction(1)
    F_tot = Fraction(1)
    S_tot = Fraction(304, 125)

    for arr in (a, b, c, alpha, beta, gamma):
        assert len(arr) == N_SITES and all(v > 0 for v in arr)
    assert E_tot > 0 and F_tot > 0 and S_tot > 0
    return a, b, c, alpha, beta, gamma, E_tot, F_tot, S_tot


# --- Symbolic mass-action ODE elimination check in exact Q[u] -------------------------------

def derive_and_verify_elimination(a, b, c, alpha, beta, gamma, E_tot, F_tot, S_tot):
    """Derive exact steady-state parametrization and univariate N(u) directly from the 30 rates,
    and symbolically verify ALL 18 ODEs and 3 conservation laws in exact Q[u]."""
    n = N_SITES
    K = [(b[i] + c[i]) / a[i] for i in range(n)]
    L = [(beta[i] + gamma[i]) / alpha[i] for i in range(n)]
    lam_step = [(c[i] / K[i]) / (gamma[i] / L[i]) for i in range(n)]
    Lam = [Fraction(1)]
    for i in range(n):
        Lam.append(Lam[-1] * lam_step[i])

    p_poly = [Lam[i] / K[i] for i in range(n)]
    q_poly = [Lam[i + 1] / L[i] for i in range(n)]
    C_poly = list(Lam)
    D_poly = [F_tot * p_poly[i] - E_tot * q_poly[i] for i in range(n)]
    # G(u) = A(u) - u * Btilde(u)
    G_poly = poly_sub_q(p_poly, [Fraction(0)] + q_poly)
    EF_poly = [E_tot, -F_tot]  # E_tot - F_tot * u

    # Rational expressions with common denominator Den(u) = u * D(u) * G(u):
    # F(u) = D(u) / G(u)  -> num_F = u * D^2
    # E(u) = u * F(u)     -> num_E = u^2 * D^2
    # S_0(u) = (E_tot - F_tot*u) / (u * D(u)) -> num_S0 = (E_tot - F_tot*u) * G(u)
    # S_k(u) = Lam_k * u^k * S_0(u)
    # ES_i(u) = (Lam_i / K_i) * u^{i+1} * S_0(u) * F(u) = p_i * u^i * (E_tot - F_tot*u) / G(u)
    # FS_{i+1}(u) = (Lam_{i+1} / L_i) * u^{i+1} * S_0(u) * F(u) = q_i * u^i * (E_tot - F_tot*u) / G(u)
    u_poly = [Fraction(0), Fraction(1)]
    Den = poly_mul_q(u_poly, poly_mul_q(D_poly, G_poly))  # u * D(u) * G(u)
    uD = poly_mul_q(u_poly, D_poly)

    # Represent each species X as numerator P_X(u) over Den(u)
    F_num = poly_mul_q(uD, D_poly)
    E_num = poly_mul_q(u_poly, F_num)
    S_num = []
    for k in range(n + 1):
        uk = [Fraction(0)] * k + [Lam[k]]
        S_num.append(poly_mul_q(uk, poly_mul_q(EF_poly, G_poly)))
    ES_num = []
    FS_num = []
    for i in range(n):
        ui = [Fraction(0)] * i + [Fraction(1)]
        base = poly_mul_q(ui, poly_mul_q(uD, EF_poly))
        ES_num.append(poly_scale_q(base, p_poly[i]))
        FS_num.append(poly_scale_q(base, q_poly[i]))

    # Verify ALL 18 mass-action ODEs vanish identically in Q[u] (after multiplying by Den^2)!
    # Forward reaction fluxes multiplied by Den^2:
    #   r_on_E[i]  = a_i * S_num[i] * E_num
    #   r_off_E[i] = b_i * ES_num[i] * Den
    #   r_cat_E[i] = c_i * ES_num[i] * Den
    #   r_on_F[i]  = alpha_i * S_num[i+1] * F_num
    #   r_off_F[i] = beta_i * FS_num[i] * Den
    #   r_cat_F[i] = gamma_i * FS_num[i] * Den
    r_on_E = [poly_scale_q(poly_mul_q(S_num[i], E_num), a[i]) for i in range(n)]
    r_off_E = [poly_scale_q(poly_mul_q(ES_num[i], Den), b[i]) for i in range(n)]
    r_cat_E = [poly_scale_q(poly_mul_q(ES_num[i], Den), c[i]) for i in range(n)]
    r_on_F = [poly_scale_q(poly_mul_q(S_num[i + 1], F_num), alpha[i]) for i in range(n)]
    r_off_F = [poly_scale_q(poly_mul_q(FS_num[i], Den), beta[i]) for i in range(n)]
    r_cat_F = [poly_scale_q(poly_mul_q(FS_num[i], Den), gamma[i]) for i in range(n)]

    # d(ES_i)/dt = r_on_E[i] - r_off_E[i] - r_cat_E[i] == 0
    for i in range(n):
        assert poly_sub_q(r_on_E[i], poly_add_q(r_off_E[i], r_cat_E[i])) == []
    # d(FS_{i+1})/dt = r_on_F[i] - r_off_F[i] - r_cat_F[i] == 0
    for i in range(n):
        assert poly_sub_q(r_on_F[i], poly_add_q(r_off_F[i], r_cat_F[i])) == []
    # d(E)/dt = sum_i (-r_on_E[i] + r_off_E[i] + r_cat_E[i]) == 0
    dE = []
    for i in range(n):
        dE = poly_add_q(dE, poly_sub_q(poly_add_q(r_off_E[i], r_cat_E[i]), r_on_E[i]))
    assert dE == []
    # d(F)/dt = sum_i (-r_on_F[i] + r_off_F[i] + r_cat_F[i]) == 0
    dF = []
    for i in range(n):
        dF = poly_add_q(dF, poly_sub_q(poly_add_q(r_off_F[i], r_cat_F[i]), r_on_F[i]))
    assert dF == []
    # d(S_k)/dt == 0 for k = 0..n
    for k in range(n + 1):
        dSk = []
        if k < n:
            dSk = poly_add_q(dSk, poly_sub_q(r_off_E[k], r_on_E[k]))
            dSk = poly_add_q(dSk, r_cat_F[k])
        if k > 0:
            dSk = poly_add_q(dSk, r_cat_E[k - 1])
            dSk = poly_add_q(dSk, poly_sub_q(r_off_F[k - 1], r_on_F[k - 1]))
        assert dSk == [], f"d(S_{k})/dt did not vanish symbolically!"

    # Verify E_tot and F_tot conservation laws identically over Q[u]
    sum_E = E_num
    for i in range(n):
        sum_E = poly_add_q(sum_E, ES_num[i])
    assert poly_sub_q(sum_E, poly_scale_q(Den, E_tot)) == []

    sum_F = F_num
    for i in range(n):
        sum_F = poly_add_q(sum_F, FS_num[i])
    assert poly_sub_q(sum_F, poly_scale_q(Den, F_tot)) == []

    # Substrate conservation numerator: sum_k S_num[k] + sum_i (ES_num[i] + FS_num[i]) - S_tot * Den
    sum_S = []
    for k in range(n + 1):
        sum_S = poly_add_q(sum_S, S_num[k])
    for i in range(n):
        sum_S = poly_add_q(sum_S, poly_add_q(ES_num[i], FS_num[i]))
    N_raw_q = poly_sub_q(sum_S, poly_scale_q(Den, S_tot))
    N_z = poly_q_to_primitive_z(N_raw_q)

    return {
        "Lam": Lam, "p": p_poly, "q": q_poly,
        "D": D_poly, "G": G_poly, "N_z": N_z,
    }


# --- Rigorous interval evaluation of all 18 species, 21 equations, and 18x18 Jacobian -------

def eval_poly_iv(coeffs_q, u_iv):
    acc = IV(0)
    for c in reversed(coeffs_q):
        acc = acc * u_iv + IV(c)
    return acc


def verify_root_box_iv(u_lo, u_hi, rates, elim):
    """Certify positive concentrations, zero residuals, and nonsingular 15x15 reduced Jacobian
    using 80-digit outward-rounded Decimal interval arithmetic."""
    a, b, c, alpha, beta, gamma, E_tot, F_tot, S_tot = rates
    n = N_SITES
    u = IV(u_lo, u_hi)
    EF = IV(E_tot) - IV(F_tot) * u
    D = eval_poly_iv(elim["D"], u)
    G = eval_poly_iv(elim["G"], u)
    assert EF.lo > 0 and D.lo > 0 and G.lo > 0

    F = D / G
    E = u * F
    S0 = EF / (u * D)
    S = [S0]
    u_pow = IV(1)
    for k in range(1, n + 1):
        u_pow = u_pow * u
        S.append(IV(elim["Lam"][k]) * u_pow * S0)
    ES = []
    FS = []
    for i in range(n):
        K_i = (b[i] + c[i]) / a[i]
        L_i = (beta[i] + gamma[i]) / alpha[i]
        ES.append(S[i] * E / IV(K_i))
        FS.append(S[i + 1] * F / IV(L_i))

    # 18 species ordering: [E, F, S_0..S_5, ES_0..ES_4, FS_1..FS_5]
    species = [E, F] + S + ES + FS
    assert len(species) == 18
    for idx, val in enumerate(species):
        assert val.lo > 0, f"Species {idx} not strictly positive: [{val.lo}, {val.hi}]"

    # Verify all 18 ODE residuals contain 0
    r_on_E = [IV(a[i]) * S[i] * E for i in range(n)]
    r_off_E = [IV(b[i]) * ES[i] for i in range(n)]
    r_cat_E = [IV(c[i]) * ES[i] for i in range(n)]
    r_on_F = [IV(alpha[i]) * S[i + 1] * F for i in range(n)]
    r_off_F = [IV(beta[i]) * FS[i] for i in range(n)]
    r_cat_F = [IV(gamma[i]) * FS[i] for i in range(n)]

    res_E = IV(0)
    res_F = IV(0)
    for i in range(n):
        res_ES = r_on_E[i] - r_off_E[i] - r_cat_E[i]
        res_FS = r_on_F[i] - r_off_F[i] - r_cat_F[i]
        assert res_ES.contains_zero() and res_FS.contains_zero()
        res_E = res_E - res_ES
        res_F = res_F - res_FS
    assert res_E.contains_zero() and res_F.contains_zero()
    for k in range(n + 1):
        res_Sk = IV(0)
        if k < n:
            res_Sk = res_Sk + r_off_E[k] - r_on_E[k] + r_cat_F[k]
        if k > 0:
            res_Sk = res_Sk + r_cat_E[k - 1] + r_off_F[k - 1] - r_on_F[k - 1]
        assert res_Sk.contains_zero()

    # Verify all 3 conservation residuals contain 0
    c_E = E
    c_F = F
    c_S = IV(0)
    for k in range(n + 1):
        c_S = c_S + S[k]
    for i in range(n):
        c_E = c_E + ES[i]
        c_F = c_F + FS[i]
        c_S = c_S + ES[i] + FS[i]
    assert (c_E - IV(E_tot)).contains_zero()
    assert (c_F - IV(F_tot)).contains_zero()
    assert (c_S - IV(S_tot)).contains_zero()

    # Build exact 18x18 augmented Jacobian M_aug:
    # Columns: 0=E, 1=F, 2..7=S_0..S_5, 8..12=ES_0..ES_4, 13..17=FS_1..FS_5
    # Rows 0, 1, 2: conservation gradients (E_tot, F_tot, S_tot) replacing dE/dt, dF/dt, dS_0/dt
    # Rows 3..7:  dS_1/dt .. dS_5/dt
    # Rows 8..12: dES_0/dt .. dES_4/dt
    # Rows 13..17: dFS_1/dt .. dFS_5/dt
    M = [[IV(0) for _ in range(18)] for _ in range(18)]

    # Row 0: grad(E_tot) = E + sum ES_i
    M[0][0] = IV(1)
    for i in range(n):
        M[0][8 + i] = IV(1)
    # Row 1: grad(F_tot) = F + sum FS_{i+1}
    M[1][1] = IV(1)
    for i in range(n):
        M[1][13 + i] = IV(1)
    # Row 2: grad(S_tot) = sum S_k + sum ES_i + sum FS_{i+1}
    for k in range(n + 1):
        M[2][2 + k] = IV(1)
    for i in range(n):
        M[2][8 + i] = IV(1)
        M[2][13 + i] = IV(1)

    # Rows 3..7: dS_k/dt for k = 1..5
    for k in range(1, n + 1):
        row = 2 + k
        # + c_{k-1} ES_{k-1} + beta_{k-1} FS_k - alpha_{k-1} S_k F
        M[row][8 + (k - 1)] = M[row][8 + (k - 1)] + IV(c[k - 1])
        M[row][13 + (k - 1)] = M[row][13 + (k - 1)] + IV(beta[k - 1])
        M[row][2 + k] = M[row][2 + k] - IV(alpha[k - 1]) * F
        M[row][1] = M[row][1] - IV(alpha[k - 1]) * S[k]
        if k < n:
            # + b_k ES_k - a_k S_k E + gamma_k FS_{k+1}
            M[row][8 + k] = M[row][8 + k] + IV(b[k])
            M[row][2 + k] = M[row][2 + k] - IV(a[k]) * E
            M[row][0] = M[row][0] - IV(a[k]) * S[k]
            M[row][13 + k] = M[row][13 + k] + IV(gamma[k])

    # Rows 8..12: dES_i/dt = a_i S_i E - (b_i + c_i) ES_i
    for i in range(n):
        row = 8 + i
        M[row][2 + i] = IV(a[i]) * E
        M[row][0] = IV(a[i]) * S[i]
        M[row][8 + i] = IV(-(b[i] + c[i]))

    # Rows 13..17: dFS_{i+1}/dt = alpha_i S_{i+1} F - (beta_i + gamma_i) FS_{i+1}
    for i in range(n):
        row = 13 + i
        M[row][2 + i + 1] = IV(alpha[i]) * F
        M[row][1] = IV(alpha[i]) * S[i + 1]
        M[row][13 + i] = IV(-(beta[i] + gamma[i]))

    # Rigorous interval Gaussian elimination with partial pivoting (by largest abs_lo)
    det_iv = IV(1)
    sign_swaps = 1
    for col in range(18):
        piv_r = max(range(col, 18), key=lambda r: M[r][col].abs_lo())
        assert M[piv_r][col].is_nonzero(), f"Interval pivot contains zero at col={col}"
        if piv_r != col:
            M[col], M[piv_r] = M[piv_r], M[col]
            sign_swaps = -sign_swaps
        pv = M[col][col]
        det_iv = det_iv * pv
        for r in range(col + 1, 18):
            fac = M[r][col] / pv
            M[r][col] = IV(0)
            for j in range(col + 1, 18):
                M[r][j] = M[r][j] - fac * M[col][j]
    if sign_swaps < 0:
        det_iv = -det_iv
    assert det_iv.is_nonzero(), "Augmented Jacobian determinant interval contains zero!"
    return min(v.lo for v in species), det_iv


def main():
    t0 = time.monotonic()
    rates = get_parameters()
    elim = derive_and_verify_elimination(*rates)
    N_z = elim["N_z"]
    assert len(N_z) - 1 == 2 * N_SITES + 1  # degree 11

    # Exact primitive Sturm sequence on (0, 1)
    chain = build_sturm_chain(N_z)
    lo_all, hi_all = Fraction(0), Fraction(1)
    assert eval_poly_z_at_frac(N_z, lo_all) != 0 and eval_poly_z_at_frac(N_z, hi_all) != 0
    n_roots = sturm_variations(chain, lo_all) - sturm_variations(chain, hi_all)
    assert n_roots == 9, f"Expected 9 roots in (0, 1), got {n_roots}"

    brackets = isolate_roots_sturm(chain, lo_all, hi_all)
    assert len(brackets) == 9

    # Verify pairwise disjointness and refine each bracket to width < 1e-35
    target_w = Fraction(1, 10**35)
    refined = []
    prev_hi = Fraction(0)
    for idx, (bl, bh) in enumerate(brackets, start=1):
        assert bl >= prev_hi
        rl, rh = refine_bracket(N_z, bl, bh, target_w)
        assert rl > prev_hi and rh < Fraction(1)
        prev_hi = rh
        min_conc, det_iv = verify_root_box_iv(rl, rh, rates, elim)
        refined.append((rl, rh))
        u_mid = CTX_FLOOR.divide(Decimal(rl.numerator + rh.numerator), Decimal(2 * rl.denominator)) if rl.denominator == rh.denominator else CTX_FLOOR.divide(Decimal((rl + rh).numerator), Decimal((rl + rh).denominator) * 2)
        det_sign = "+" if det_iv.lo > 0 else "-"
        print(
            f"[root {idx}/9] u ~= {u_mid:.6e} | min_conc > {min_conc:.3e} | det(M_aug) sign={det_sign} (|det| > {det_iv.abs_lo():.3e})",
            file=sys.stderr, flush=True,
        )

    dt = time.monotonic() - t0
    print(
        f"Certified N = {len(refined)} nondegenerate positive steady states for n = {N_SITES} in {dt:.2f}s",
        file=sys.stderr, flush=True,
    )
    print(json.dumps({"interval": ["9", "9"]}))


if __name__ == "__main__":
    main()
